Maize nucleolus organizer region is involved in heterosis
================
Johan Zicola
2026-12-01 14:55:58

- [Description](#description)
- [Scripts](#scripts)
  - [Convert a text list to a R
    vector](#convert-a-text-list-to-a-r-vector)
  - [R libraries and functions](#r-libraries-and-functions)
- [rRNA annotation](#rrna-annotation)
  - [Install Infernal](#install-infernal)
  - [Script Infernal to GFF](#script-infernal-to-gff)
  - [B73 NAM5](#b73-nam5)
    - [NOR coordinates](#nor-coordinates)
    - [A/T polymorphisms](#at-polymorphisms)
  - [B73 Koren](#b73-koren)
    - [NOR coordinates](#nor-coordinates-1)
    - [A/T polymorphisms](#at-polymorphisms-1)
  - [Mo17 CAU2](#mo17-cau2)
    - [NOR coordinates](#nor-coordinates-2)
    - [A/T polymorphisms](#at-polymorphisms-2)
  - [WGS B73 data for A/T call](#wgs-b73-data-for-at-call)
  - [Genes in the NOR B73 NAM5](#genes-in-the-nor-b73-nam5)
  - [RegionA analysis](#regiona-analysis)
    - [Genes present in RegionA](#genes-present-in-regiona)
    - [Genes in NOR genes without not in RegionA
      genes](#genes-in-nor-genes-without-not-in-regiona-genes)
  - [GO analysis NOR genes and
    RegionA](#go-analysis-nor-genes-and-regiona)
    - [NOR genes](#nor-genes)
    - [RegionA genes](#regiona-genes)
    - [NOR genes w/o RegionA genes](#nor-genes-wo-regiona-genes)
- [Phenotypic analysis growth
  chamber](#phenotypic-analysis-growth-chamber)
  - [Summary 13 DAS](#summary-13-das)
    - [By experiment](#by-experiment)
    - [Comparison heterozygous and homozygous NORs -
      13DAS](#comparison-heterozygous-and-homozygous-nors---13das)
    - [B73xMo17](#b73xmo17)
    - [B73xb015](#b73xb015)
    - [b131xB73](#b131xb73)
    - [b172xB73](#b172xb73)
    - [B73xb172](#b73xb172)
    - [m047xMo17](#m047xmo17)
  - [Summary Heterosis](#summary-heterosis)
- [Phenotypic analysis field trials](#phenotypic-analysis-field-trials)
  - [2022](#2022)
  - [2024](#2024)
  - [2025](#2025)
  - [Data](#data)
  - [Plant height at flowering](#plant-height-at-flowering)
    - [Summary by genotype](#summary-by-genotype)
    - [By year](#by-year)
    - [B73xMo17](#b73xmo17-1)
    - [B73xb015](#b73xb015-1)
    - [b015xB73](#b015xb73)
    - [B73xb131](#b73xb131)
    - [b131xB73](#b131xb73-1)
    - [B73xb172](#b73xb172-1)
    - [b172xB73](#b172xb73-1)
    - [Mo17xm047](#mo17xm047)
    - [m047xMo17](#m047xmo17-1)
    - [Heterosis plant height at
      flowering](#heterosis-plant-height-at-flowering)
  - [Grain yield](#grain-yield)
    - [Summary by genotype](#summary-by-genotype-1)
    - [By year](#by-year-1)
    - [B73xMo17](#b73xmo17-2)
    - [B73xb015](#b73xb015-2)
    - [b015xB73](#b015xb73-1)
    - [B73xb131](#b73xb131-1)
    - [b131xB73](#b131xb73-2)
    - [B73xb172](#b73xb172-2)
    - [b172xB73](#b172xb73-2)
    - [Mo17xm047](#mo17xm047-1)
    - [m047xMo17](#m047xmo17-2)
    - [Heterosis grain yield](#heterosis-grain-yield)
- [RNA-seq analysis](#rna-seq-analysis)
  - [Data](#data-1)
  - [Ressources](#ressources)
    - [Genes co-regulated genes with rRNAs (Li et al.,
      2018)](#genes-co-regulated-genes-with-rrnas-li-et-al-2018)
    - [Genes Birdseye 2021](#genes-birdseye-2021)
    - [Non-additively expressed genes Pitz
      2025](#non-additively-expressed-genes-pitz-2025)
    - [9 Housekeeping genes Lin et al
      2014](#9-housekeeping-genes-lin-et-al-2014)
  - [Quality check fastq files](#quality-check-fastq-files)
  - [Introgression calling](#introgression-calling)
    - [Reference genome](#reference-genome)
    - [Get GTF file](#get-gtf-file)
    - [HISAT2 mapping](#hisat2-mapping)
    - [Genome index](#genome-index)
    - [Map reads, including exon and splicing site
      information](#map-reads-including-exon-and-splicing-site-information)
    - [Keep only reads mapping to chromosomes
      1-10](#keep-only-reads-mapping-to-chromosomes-1-10)
    - [Map introgressions](#map-introgressions)
    - [Genes in introgression](#genes-in-introgression)
  - [Allele-specific expression A/T
    25S](#allele-specific-expression-at-25s)
    - [Data trimming](#data-trimming)
    - [Mapping to active 35S transcriptional
      unit](#mapping-to-active-35s-transcriptional-unit)
    - [A/T calling](#at-calling)
    - [Strand mapping bias](#strand-mapping-bias)
    - [Mapping bowtie 3 mismatches
      RNA-seq](#mapping-bowtie-3-mismatches-rna-seq)
  - [Gene expression analysis](#gene-expression-analysis)
    - [Creating Salmon indexes](#creating-salmon-indexes)
    - [Mapping with Salmon](#mapping-with-salmon)
    - [Mapping rate](#mapping-rate)
    - [Fungal contamination in
      B73xb172_3](#fungal-contamination-in-b73xb172_3)
    - [Import read count in R](#import-read-count-in-r)
    - [PCA gene expression](#pca-gene-expression)
    - [PCA gene expression without introgressed
      genes](#pca-gene-expression-without-introgressed-genes)
    - [Expression genes RegionA](#expression-genes-regiona)
    - [Expression NOR genes](#expression-nor-genes)
    - [Expression NOR genes outside of
      RegionA](#expression-nor-genes-outside-of-regiona)
    - [Expression control genes](#expression-control-genes)
    - [b015 and B73xb015 outsider](#b015-and-b73xb015-outsider)
    - [Expression ribosomal proteins](#expression-ribosomal-proteins)
  - [35S expression levels](#35s-expression-levels)
    - [Use an active copy (T allele) for
      mapping](#use-an-active-copy-t-allele-for-mapping)
    - [Create index Salmon](#create-index-salmon)
    - [Mapping with Salmon](#mapping-with-salmon-1)
    - [Import data in DESeq2](#import-data-in-deseq2)
    - [Statistics](#statistics)
- [Non-additive gene analysis](#non-additive-gene-analysis)
  - [B73, Mo17, B73xMo17](#b73-mo17-b73xmo17)
  - [b015, B73, B73xb015](#b015-b73-b73xb015)
    - [b015 vs B73xb015](#b015-vs-b73xb015)
    - [B73 vs B73xb015](#b73-vs-b73xb015)
    - [Overlap](#overlap)
  - [b131, B73, b131xB73](#b131-b73-b131xb73)
  - [b172, B73, b172xB73](#b172-b73-b172xb73)
  - [b172, B73, B73xb172](#b172-b73-b73xb172)
  - [b172, B73, B73xb172, b172xB73](#b172-b73-b73xb172-b172xb73)
  - [Mo17, m047, m047xMo17](#mo17-m047-m047xmo17)
  - [Overlap NA genes](#overlap-na-genes)
    - [GO analysis overlap](#go-analysis-overlap)
- [Deviation from the mid-parent value (DMP)
  analysis](#deviation-from-the-mid-parent-value-dmp-analysis)
  - [Functions](#functions)
  - [9 housekeeping genes](#9-housekeeping-genes)
  - [ZmR1 (Zm00001eb429330)](#zmr1-zm00001eb429330)
  - [Tail of the distribution](#tail-of-the-distribution)
  - [NA all vs NA introgressed genes](#na-all-vs-na-introgressed-genes)
  - [Overlap tail NA genes](#overlap-tail-na-genes)
    - [Top NA genes](#top-na-genes)
    - [Bottom NA genes](#bottom-na-genes)
    - [Overlap with introgressed
      genes](#overlap-with-introgressed-genes)
    - [Overlap with cleavage sites](#overlap-with-cleavage-sites)
- [](#section)
- [TraPR](#trapr)
- [Data](#data-2)
- [Trimming](#trimming)
- [Mapping](#mapping)
- [Format data](#format-data)
- [Merge data](#merge-data)
- [PCA expression](#pca-expression)
- [Reads per million analysis](#reads-per-million-analysis)
  - [sRNA expression overview](#srna-expression-overview)
  - [Sequence diversity](#sequence-diversity)
  - [UNITAS analysis all sRNAs](#unitas-analysis-all-srnas)
    - [Install software](#install-software)
    - [Get TE annotation](#get-te-annotation)
    - [Run Unitas](#run-unitas)
  - [Size profile of rRFs](#size-profile-of-rrfs)
    - [rRF expression overview](#rrf-expression-overview)
  - [Map to 35S allele T](#map-to-35s-allele-t)
- [sRNA-seq analysis](#srna-seq-analysis)
  - [Data](#data-3)
  - [Trimming](#trimming-1)
  - [Fastqc](#fastqc)
  - [Allele-specific expression A/T
    35S](#allele-specific-expression-at-35s)
    - [Mapping](#mapping-1)
    - [A/T calling](#at-calling-1)
    - [Call all variants](#call-all-variants)
    - [Strand mapping bias](#strand-mapping-bias-1)
    - [Mapping with 3 mismatches
      allowed](#mapping-with-3-mismatches-allowed)
  - [Mapping to B73 genome](#mapping-to-b73-genome)
  - [Format data](#format-data-1)
  - [Merge data](#merge-data-1)
  - [PCA small RNA expression](#pca-small-rna-expression)
  - [Discard b131xB73_rep1](#discard-b131xb73_rep1)
  - [PCA sRNAs for each cross](#pca-srnas-for-each-cross)
    - [All crosses](#all-crosses)
    - [B73, Mo17, B73xMo17](#b73-mo17-b73xmo17-1)
    - [b015, B73, B73xb015](#b015-b73-b73xb015-1)
    - [b131, B73, b131xB73](#b131-b73-b131xb73-1)
    - [b172, B73, b172xB73](#b172-b73-b172xb73-1)
    - [b172, B73, B73xb172](#b172-b73-b73xb172-1)
    - [b172, B73, B73xb172, b172xB73](#b172-b73-b73xb172-b172xb73-1)
    - [Mo17, m047, m047xMo17](#mo17-m047-m047xmo17-1)
  - [Reads per million analysis](#reads-per-million-analysis-1)
    - [All data](#all-data)
    - [sRNA expression overview](#srna-expression-overview-1)
    - [Sequence diversity](#sequence-diversity-1)
  - [UNITAS analysis all sRNAs](#unitas-analysis-all-srnas-1)
    - [Install software](#install-software-1)
    - [Get TE annotation](#get-te-annotation-1)
    - [Run Unitas](#run-unitas-1)
  - [PCA for rRFS only](#pca-for-rrfs-only)
    - [rRFs mapping to 35S (T active
      allele)](#rrfs-mapping-to-35s-t-active-allele)
    - [Position sRFs](#position-srfs)
    - [35S-mapped rRFs RPM](#35s-mapped-rrfs-rpm)
    - [Expression levels](#expression-levels)
    - [DEG analysis](#deg-analysis)
- [TE-derived sRNAs expression relative to
  rRFs](#te-derived-srnas-expression-relative-to-rrfs)
  - [No normalization](#no-normalization)
    - [24-nt](#24-nt)
    - [22-nt](#22-nt)
  - [rRF normalization](#rrf-normalization)
    - [24-nt TEs](#24-nt-tes)
    - [22-nt TEs](#22-nt-tes)
  - [miRNA normalization](#mirna-normalization)
    - [24-nt TEs](#24-nt-tes-1)
    - [22-nt TEs](#22-nt-tes-1)
- [](#section-2)
- [A/T allele-specific expression
  analysis](#at-allele-specific-expression-analysis)
- [Degradome analysis](#degradome-analysis)
- [Data](#data-4)
  - [Fastqc raw reads](#fastqc-raw-reads)
  - [Trimming](#trimming-2)
  - [Fastqc trimmed reads](#fastqc-trimmed-reads)
  - [Mapping](#mapping-2)
  - [Format data](#format-data-2)
  - [Merge data](#merge-data-2)
  - [PCA expression](#pca-expression-1)
  - [Cleaveland analysis](#cleaveland-analysis)
    - [Installation](#installation)
    - [Generate degradome density
      files](#generate-degradome-density-files)
    - [Check miR168 degradome profile](#check-mir168-degradome-profile)
    - [Understand p-value calculation](#understand-p-value-calculation)
    - [miRNA analysis](#mirna-analysis-1)
  - [Cleaveland run on RISC-loaded
    rRFs](#cleaveland-run-on-risc-loaded-rrfs)
    - [RISC-loaded rRFs mapping cDNA with max 1
      mismatch](#risc-loaded-rrfs-mapping-cdna-with-max-1-mismatch)
    - [Parallel GSTAr runs](#parallel-gstar-runs)
    - [Merge GSTAr output](#merge-gstar-output)
    - [Cleaveland run](#cleaveland-run)
    - [Import in R](#import-in-r-1)
    - [Overlap sRNAs](#overlap-srnas)
    - [Overlap with NA sRNAs](#overlap-with-na-srnas)
    - [Nucleotide distribution](#nucleotide-distribution)
    - [Expression rRFs](#expression-rrfs)
    - [Overlap genes](#overlap-genes)
    - [Check sRNAs targeting the 10 overlapping
      genes](#check-srnas-targeting-the-10-overlapping-genes)
    - [Overlap DMP 5%](#overlap-dmp-5)
    - [GO analysis all 114 target
      genes](#go-analysis-all-114-target-genes)
    - [GO analysis overlap hybrids](#go-analysis-overlap-hybrids)
    - [GO analysis 10 genes found in
      all](#go-analysis-10-genes-found-in-all)
    - [GO analysis genes found in
      b131xB73](#go-analysis-genes-found-in-b131xb73)
    - [Degradome plots for the 10
      genes](#degradome-plots-for-the-10-genes)
    - [rRFs found only in hybrids](#rrfs-found-only-in-hybrids)
    - [Promising candidates](#promising-candidates)
    - [Expression of the genes](#expression-of-the-genes)
    - [Filtering degradome files](#filtering-degradome-files)
  - [Rerun with 3’ trimmed reads](#rerun-with-3-trimmed-reads)
    - [21-nt analysis](#21-nt-analysis)
    - [GO analysis all genes mapped
      (229)](#go-analysis-all-genes-mapped-229)
    - [GO analysis genes not overlapping rDNA genes
      (113)](#go-analysis-genes-not-overlapping-rdna-genes-113)
    - [GO analysis genes overlapping rDNA genes
      (116)](#go-analysis-genes-overlapping-rdna-genes-116)
    - [Overlap with Cleaveland output](#overlap-with-cleaveland-output)
    - [DMP values 6 genes](#dmp-values-6-genes)
    - [Expression of the 6 genes](#expression-of-the-6-genes)
    - [Expression of the 8 rRFs](#expression-of-the-8-rrfs)
    - [Exclude genes that overlap with rRNA
      annotations](#exclude-genes-that-overlap-with-rrna-annotations)
    - [Overlap with cleaveland cut](#overlap-with-cleaveland-cut)
    - [Any overlap with the DMP genes?](#any-overlap-with-the-dmp-genes)
    - [Check expression of most expressed
      rRFs](#check-expression-of-most-expressed-rrfs)
    - [Heatmap](#heatmap)
    - [Check expression of miRNA](#check-expression-of-mirna)
  - [Cleaveland random subset](#cleaveland-random-subset)
- [Authors](#authors)
- [License](#license)

# Description

This repository contains the bioinformatic analysis of the paper Zicola
et al.

# Scripts

## Convert a text list to a R vector

[`list_to_rvector.sh`](scripts/list_to_rvector.sh)

``` bash
#!/bin/bash

list_file="$1"

if [[ -z "$list_file" ]]; then
  echo "Usage: $0 list_file"
  echo "Convert a list of elements in text file to a R vector"
  exit 1
fi

n=$(wc -l < "$list_file")

printf "c("
while read -r elem; do
  printf "\"$elem\""
  n=$((n-1))
  if ((n > 0)); then
    printf ","
  fi
done < "$list_file"
printf ")\n"
```

``` bash

cat list.txt
Zm00001eb262530
Zm00001eb262540
Zm00001eb262550
Zm00001eb262560
Zm00001eb262570
Zm00001eb262580
Zm00001eb262590
Zm00001eb262600
Zm00001eb262610
Zm00001eb262630

bash list_to_rvector.sh list.txt

c("Zm00001eb262530","Zm00001eb262540","Zm00001eb262550","Zm00001eb262560","Zm00001eb262570","Zm00001eb262580","Zm00001eb262590","Zm00001eb262600","Zm00001eb262610","Zm00001eb262630")
```

The output can be copy-pasted in R to easily create a large R vector.

## R libraries and functions

``` r
# Plotting packages
library(tidyverse)
library(ggpubr)
library(gghighlight)
library(VennDiagram)
library(grid)
library(patchwork)
library(corrplot)
library(chromoMap)

# Statistics for agronomy (https://cran.r-project.org/web/packages/agricolae/agricolae.pdf)
library(agricolae)
library(multcomp)
library(multcompView)
library(emmeans)

# linear mixed-effects model 
library(lme4)
library(remedy)
library(styler)

# RNA-seq
library(DESeq2)
library(Biostrings)
library(viridis)
library(tximport)
library(EnhancedVolcano)
library(ComplexHeatmap)
library(SuperExactTest)
library(GeneOverlap)

# Source function for GO analysis (download repo https://github.com/johanzi/GOMAP_maize_B73_NAM5)
source("P:/git_repositories/GOMAP_maize_B73_NAM5/go_functions.R", chdir = T)

# Format cleaveland output into a neat R dataframe
format_cleaveland_output <- function(path_to_file){
  
  if(!file.exists(path_to_file)){
      stop("Input file does not exists")
  }
  
  # Get significant hits
  df_cleaveland_raw <- read.delim(path_to_file, 
                                header=TRUE, skip = 8)

  # Retrieve query sRNAs and target region from column "Sequence"
  df_cleaveland <- df_cleaveland_raw %>% 
    separate(Sequence, c("target_seq", "query_seq"),sep = "&", remove=F)
  
  # Change Us to Ts
  df_cleaveland$target_seq <- gsub("U", "T", df_cleaveland$target_seq)
  df_cleaveland$query_seq <- gsub("U", "T", df_cleaveland$query_seq)
  
  # Remove hyphens from sequences (prevent querying afterwards)
  df_cleaveland$target_seq <- gsub("-", "", df_cleaveland$target_seq)
  df_cleaveland$query_seq <- gsub("-", "", df_cleaveland$query_seq)
  
  # Get unique geneID
  df_cleaveland <- df_cleaveland %>% 
    separate(Transcript, c("geneID", "Tnum"),sep = "_", remove = F)
  
  return(df_cleaveland)
}


fasta_to_df <- function(path){
  fasta = readLines(path)
  ids = grepl(">", fasta)
  f = data.frame(
    id = sub(">", "", fasta[ids]),
    sequence = tapply(fasta[!ids], cumsum(ids)[!ids], function(x) {
      paste(x, collapse = "")
    }))
  return(f)
}

make_fasta <-  function(vector_sequence, path_output, sequence_names){
  if(is.vector(vector_sequence)){
    len_seq <- length(vector_sequence)
    Xfasta <- character(len_seq * 2)
    if(missing(sequence_names)){
      Xfasta[c(TRUE, FALSE)] <- paste0(">seq", 1:len_seq)
    } else {
      Xfasta[c(TRUE, FALSE)] <- sequence_names
    }
    Xfasta[c(FALSE, TRUE)] <- as.character(vector_sequence)
    writeLines(Xfasta, path_output)
  } 
  else {
      stop("Argument is not a vector")
    }
}


perform_GO <- function(list_genes){

  list_ego_results <- ego_analysis(list_genes)
  
  lapply(list_ego_results, function(x) sum(x@result$p.adjust < 0.05))
  
  df_ego_analysis <- enrichResult2dataframe(list_ego_results)
  
  df_ego_analysis_significant <- df_ego_analysis %>% dplyr::filter(p.adjust < 0.05)
  
  p1 <- df_ego_analysis_significant %>% filter(ontology=="BP") %>% arrange(qvalue) %>% 
    head(10) %>% 
    mutate(Description = fct_reorder(Description, FoldEnrich)) %>%
    ggplot(aes(x=FoldEnrich, y=Description, color=-log10(qvalue))) +
    geom_point(aes(size = Count))  + xlab("Fold enrichment") + 
    ylab("GO term") + 
    ggtitle("BP GO enrichment") +
    theme_bw() +
    theme(axis.text.x = element_text(color="black"),
          axis.text.y = element_text(color="black"),
          axis.ticks = element_line(color = "black")) +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_size_area(max_size = 10) +
    scale_color_viridis()
  
  p2 <- df_ego_analysis_significant %>% filter(ontology=="MF") %>% arrange(qvalue) %>% 
    head(10) %>% 
    mutate(Description = fct_reorder(Description, FoldEnrich)) %>%
    ggplot(aes(x=FoldEnrich, y=Description, color=-log10(qvalue))) +
    geom_point(aes(size = Count))  + xlab("Fold enrichment") + 
    ylab("GO term") + 
    ggtitle("MF GO enrichment") +
    theme_bw() +
    theme(axis.text.x = element_text(color="black"),
          axis.text.y = element_text(color="black"),
          axis.ticks = element_line(color = "black")) +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_size_area(max_size = 10) +
    scale_color_viridis()
  
  p3 <- df_ego_analysis_significant %>% filter(ontology=="CC") %>% arrange(qvalue) %>% 
    head(10) %>% 
    mutate(Description = fct_reorder(Description, FoldEnrich)) %>%
    ggplot(aes(x=FoldEnrich, y=Description, color=-log10(qvalue))) +
    geom_point(aes(size = Count))  + xlab("Fold enrichment") + 
    ylab("GO term") + 
    ggtitle("CC GO enrichment") +
    theme_bw() +
    theme(axis.text.x = element_text(color="black"),
          axis.text.y = element_text(color="black"),
          axis.ticks = element_line(color = "black")) +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_size_area(max_size = 10) +
    scale_color_viridis()

  p4 <- df_ego_analysis_significant %>% arrange(qvalue) %>% 
    head(10) %>% 
    mutate(Description = fct_reorder(Description, FoldEnrich)) %>%
    ggplot(aes(x=FoldEnrich, y=Description, color=-log10(qvalue))) +
    geom_point(aes(size = Count))  + xlab("Fold enrichment") + 
    ylab("GO term") + 
    ggtitle("GO enrichment") +
    theme_bw() +
    theme(axis.text.x = element_text(color="black"),
          axis.text.y = element_text(color="black"),
          axis.ticks = element_line(color = "black")) +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_size_area(max_size = 10) +
    scale_color_viridis()
  
  return(list(p1,p2,p3,p4))
  
}


plot_gene <- function(geneID, dds=dds) {
  
  data <- plotCounts(dds,
    gene = geneID, intgroup = "genotype",
    main = geneID, return = TRUE
  )

  data$genotype <- factor(data$genotype, 
                          levels = c("B73", "Mo17", "b015", "b131", 
                                     "b172", "m047", "B73xMo17", 
                                     "B73xb015", "b131xB73", "B73xb172", 
                                     "b172xB73", "m047xMo17"), ordered = T)
  p <- data %>%
    ggplot(aes(x = genotype, y = count)) +
    geom_boxplot(fill = "white", outlier.colour = NA) +
    geom_point(size = 2) +
    theme_bw() +
    ggtitle(geneID) +
    theme(plot.title = element_text(hjust = 0.5)) +
    ylab("Normalized read count") +
    xlab("Genotype") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1))
  
  return(p)
  
}

reorder_samples <- function(df) {
  df$genotype <- factor(df$genotype, 
                        levels = c("B73", "Mo17", "b015", 
                                   "b131", "b172", "m047", 
                                   "B73xMo17", "B73xb015", 
                                   "b131xB73", "B73xb172", 
                                   "b172xB73", "m047xMo17"), ordered = T)
  return(df)
}



plot_nucleotide_composition <- function(seq_list, title="Nucleotide Composition per Position"){

  require(reshape2)
  require(ggplot2)
  
  # Convert list to character vector
  seqs <- unlist(seq_list)
  
  # Split sequences into individual bases
  seq_mat <- do.call(rbind, strsplit(seqs, split = ""))
  
  # Number of positions
  n_pos <- ncol(seq_mat)
  
  # Nucleotide composition per position
  nucs <- c("A", "C", "G", "T")
  
  freq_mat <- sapply(1:n_pos, function(i) {
    table(factor(seq_mat[, i], levels = nucs)) / nrow(seq_mat)
  })
  
  freq_df <- as.data.frame(t(freq_mat))
  freq_df$Position <- 1:n_pos
  
  # Convert to long format
  freq_long <- melt(freq_df,
                    id.vars = "Position",
                    variable.name = "Nucleotide",
                    value.name = "Frequency")
  
  ggplot(freq_long, aes(x = Position, y = Frequency, fill = Nucleotide)) +
    geom_col() +
    scale_fill_manual(values = c(
      A = "#4daf4a",
      C = "#377eb8",
      G = "#ff7f00",
      T = "#e41a1c"
    )) +
    theme_minimal(base_size = 14) +
    labs(
      title = title,
      x = "Position",
      y = "Frequency"
    )
}


plot_srna_expression <- function(sequence, df=df_RPM_long) {
  
  sub_df <- df %>% filter(sequence==!!sequence)
  
  sub_df <- reorder_samples(sub_df)
  
  p <- ggplot(sub_df, aes(x = genotype, y = RPM)) +
    stat_summary(fun.y = mean, geom = "bar", position = "dodge") +
    stat_summary(fun.data = mean_se, geom = "errorbar", position = "dodge") +
    geom_point(aes(x = genotype), shape = 19, position = position_jitterdodge()) +
    scale_fill_manual(values=col) +
    theme_light() +
    ylab("RPM") +
    ggtitle(sequence) +
    theme(
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black"),
      axis.ticks = element_line(color = "black")
    ) +
    theme(plot.title = element_text(hjust = 0.5)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
  
    return(p)
}

plot_srna_expression("TGGATGTGAGTTCACCGGAGG")
```

# rRNA annotation

I use Infernal (v1.1.5) to annotate the location of ribosomal RNA genes
in the 3 assemblies:

- B73 NAM5 (Hufford et al 2021,
  <https://www.science.org/doi/10.1126/science.abg5289>)
- B73 Koren (Koren et al 2024, <https://doi.org/10.1101/gr.279334.124>)
  =\> near-T2T assembly
- Mo17 CAU-2 ( Chen et al 2023,
  <https://www.nature.com/articles/s41588-023-01419-6>) =\> T2T assembly

All 3 annotations can be found in GFF format in
`data/annotations/infernal` directory.

- B73_NAM5_rRNA.gff
- B73_T2T_rRNA.gff
- Mo17_CAU2_rRNA.gff

## Install Infernal

Annotate rRNA genes using Infernal. Check documentation:
<https://eddylab.org/infernal/Userguide.pdf>

Rfam numbers:

- 18S (RF01960)
- 5.8S (RF00002)
- 25S/28S (RF02543)
- 5S (RF00001)

``` bash

# Get tutorial
cd /user/zicola/u14929/SCRIPTS/
git clone https://github.com/EddyRivasLab/infernal.git

# Install infernal (v1.1.5)
conda create -n infernal -c bioconda -c conda-forge 

source activate infernal

conda install bioconda::infernal

cd ~/Rfam

# Get Rcpam database from the website (version 15.1)
# https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/
#   Rfam.cm.gz
# Release 15.1
wget https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/Rfam.cm.gz
gunzip Rfam.cm.gz

# Get only models for 18S, 5.8S, 25S, and 5S
cmfetch -f Rfam.cm <(printf "RF01960") > rDNA_18S.cm
cmfetch -f Rfam.cm <(printf "RF00002") > rDNA_5_8S.cm
cmfetch -f Rfam.cm <(printf "RF02543") > rDNA_25S.cm
cmfetch -f Rfam.cm <(printf "RF00001") > rDNA_5S.cm

# Check size sequences
grep "RF01960" -A 4 Rfam.cm | grep "CLEN"
CLEN     1831
grep "RF00002" -A 4 Rfam.cm | grep "CLEN"
CLEN     154
grep "RF02543" -A 4 Rfam.cm | grep "CLEN"
CLEN     3401
grep "RF00001" -A 4 Rfam.cm | grep "CLEN"
CLEN     120

# Compress and index
cmpress rDNA_18S.cm
cmpress rDNA_5_8S.cm
cmpress rDNA_25S.cm
cmpress rDNA_5S.cm

# cmfetch -f Rfam.cm <(printf "RF01960\nRF00002\nRF02543\n") > rDNA_45S.cm
# cmpress rDNA_45S.cm

head rDNA_25S.cm
INFERNAL1/a [1.1.5 | Sep 2023]
NAME     LSU_rRNA_eukarya
ACC      RF02543
DESC     Eukaryotic large subunit ribosomal RNA
STATES   10562
NODES    2815
CLEN     3401
W        4139
ALPH     RNA
RF       no

head rDNA_18S.cm
INFERNAL1/a [1.1.5 | Sep 2023]
NAME     SSU_rRNA_eukarya
ACC      RF01960
DESC     Eukaryotic small subunit ribosomal RNA
STATES   5647
NODES    1506
CLEN     1831
W        2384
ALPH     RNA
RF       no

head rDNA_5_8S.cm
INFERNAL1/a [1.1.5 | Sep 2023]
NAME     5_8S_rRNA
ACC      RF00002
DESC     5.8S ribosomal RNA
STATES   481
NODES    143
CLEN     154
W        185
ALPH     RNA
RF       no

head rDNA_5S.cm
INFERNAL1/a [1.1.5 | Sep 2023]
NAME     5S_rRNA
ACC      RF00001
DESC     5S ribosomal RNA
STATES   369
NODES    92
CLEN     120
W        138
ALPH     RNA
RF       no
```

## Script Infernal to GFF

`infernal_to_gff.sh`

Convert output in gff format. The coordinates are reverse when on second
strand. Add “information”note=” when infernal call only a partial
alignment.

``` bash

#!/bin/bash

# Usage:
# ./infernal_to_gff.sh infernal.tblout [rRNA_type]

if [ $# -lt 1 ] || [ $# -gt 2 ]; then
    echo "Usage: $0 infernal.tblout [rRNA_type]"
    exit 1
fi

INPUT="$1"
rRNA_type="$2"

if [ ! -f "$INPUT" ]; then
    echo "Error: Input file not found: $INPUT"
    exit 1
fi

awk -v name="$rRNA_type" '{
    start = $8
    end = $9
    strand = $10
    note = $11
    score= $16

    if (end < start) {
        start = $9
        end = $8
    }
    
    if (note != "no") {
      note="truncated"
      printf "%s\tcmsearch:1.1.5\trRNA\t%s\t%s\t%s\t%s\t.\tName=%s;Note=%s\n", $1, start, end, score, strand, name, note
    } else {
      printf "%s\tcmsearch:1.1.5\trRNA\t%s\t%s\t%s\t%s\t.\tName=%s\n", $1, start, end, score, strand, name
    }
    
}' <(grep -v "^#" $INPUT | sed 's/  */\t/g') | sort -k1,1 -k4,4n 
```

## B73 NAM5

B73 NAM5 assembly was described in [Hufford et al
2021](https://www.science.org/doi/full/10.1126/science.abg5289) and is
based on PacBio long combbined with Illumina short-read data, and
scaffolded with Bionano optical maps.

``` bash

# Get fasta of B73 NAM5
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0.fa.gz

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/B73_NAM5/annotation_infernal

#!/bin/bash
#
#SBATCH --job-name=cmsearch
#SBATCH --partition=scc-cpu
#SBATCH --nodes=1
#SBATCH --mem=32Gb
#SBATCH --cpus-per-task=8
#SBATCH --output=slurm/%x-%j.out
#SBATCH --error=slurm/%x-%j.err
#SBATCH --time=48:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load miniforge3

source activate infernal

input_fasta="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/Zm-B73-REFERENCE-NAM-5.0.fa"
prefix_output="B73_NAM5"

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_25S_subunits.tblout \
  -o ${prefix_output}_25S_subunits.out \
  ~/Rfam/rDNA_25S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_18S_subunits.tblout \
  -o ${prefix_output}_18S_subunits.out \
  ~/Rfam/rDNA_18S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_5_8S_subunits.tblout \
  -o ${prefix_output}_5_8S_subunits.out \
  ~/Rfam/rDNA_5_8S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_5S_subunits.tblout \
  -o ${prefix_output}_5S_subunits.out \
  ~/Rfam/rDNA_5S.cm \
  $input_fasta
```

``` bash

bash ~/SCRIPTS/diverse/infernal_to_gff.sh B73_NAM5_18S_subunits.tblout 18S_rRNA > B73_NAM5_18S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh B73_NAM5_25S_subunits.tblout 25S_rRNA > B73_NAM5_25S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh B73_NAM5_5_8S_subunits.tblout 5_8S_rRNA > B73_NAM5_5_8S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh B73_NAM5_5S_subunits.tblout 5S_rRNA > B73_NAM5_5S_subunits.gff

cat *gff |  sort -k1,1 -k4,4n > B73_NAM5_rRNA.gff
```

### NOR coordinates

The gff file `B73_NAM5_rRNA.gff` can be loaded on a Jbrowse running B73
NAM5 genome and the subunits can clearly be seed on chromosome 6:

![](images/snapshot_JBrowse_infernal_annotation_B73_NAM5.png)

Based on the location of the rDNA genes, we can define the NOR as
located at chr6:16737500-23875000 so a size of 7,137,500 bp (7.1 Mb).

``` bash

echo -e "chr6\t16737500\t23875000" > NOR.bed
```

``` r
chr <- c("chr6")
start <- c("1")
end <- c("181357234")
centromere <- c("59037500")
chromoMap_file <- data.frame(chr, as.integer(start), as.integer(end), as.integer(centromere))

NOR <- data.frame(V1=c("NOR"),
V2=c("chr6"),
V3=as.integer(16737500),
V4=as.integer(23875000),
V5=c("NOR"))

chromoMap(list(chromoMap_file), list(NOR), segment_annotation = TRUE, export.options = T)
```

![](images/chromomap_NOR_B73_NAM5.png)

### A/T polymorphisms

Check how many copies of each types in NOR and scaffolds

    >A allele
    CTTGAAAATCCGGAGGACCGAATA
    > T allele
    CTTGAAAATCCGGAGGACCGAATT

``` bash

module load samtools bowtie

# Create index of chr + scaff
bowtie-build -f Zm-B73-REFERENCE-NAM-5.0.fa index_Zm_B73_NAM5

index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/bowtie_index/index_Zm_B73_NAM5"

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/B73_NAM5
# Analysis allele A

bowtie -x $index -S -a -v 0 -c CTTGAAAATCCGGAGGACCGAATA | samtools sort | samtools view -F 4 -o kmer_CTTGAAAATCCGGAGGACCGAATA.bam
# reads processed: 1
# reads with at least one alignment: 1 (100.00%)
# reads that failed to align: 0 (0.00%)
Reported 256 alignments

samtools view kmer_CTTGAAAATCCGGAGGACCGAATA.bam | grep "chr6" | wc -l
184

samtools view kmer_CTTGAAAATCCGGAGGACCGAATA.bam | grep "scaf" | wc -l
71

samtools view kmer_CTTGAAAATCCGGAGGACCGAATA.bam  | cut -f3 | sort | uniq -c
      1 chr10
    184 chr6
      2 scaf_114
      3 scaf_126
      1 scaf_139
      4 scaf_181
      6 scaf_183
      9 scaf_258
      4 scaf_273
      1 scaf_275
      7 scaf_300
      6 scaf_332
      5 scaf_350
      8 scaf_357
      5 scaf_443
      1 scaf_48
      4 scaf_623
      4 scaf_666
      1 scaf_88


# Analysis allele T

bowtie -x $index -S -a -v 0 -c CTTGAAAATCCGGAGGACCGAATT | samtools sort | samtools view -F 4 -o kmer_CTTGAAAATCCGGAGGACCGAATT.bam

# reads processed: 1
# reads with at least one alignment: 1 (100.00%)
# reads that failed to align: 0 (0.00%)
Reported 330 alignments

samtools view kmer_CTTGAAAATCCGGAGGACCGAATT.bam | grep "chr6" | wc -l
42

samtools view kmer_CTTGAAAATCCGGAGGACCGAATT.bam | grep "scaf" | wc -l
288


samtools view kmer_CTTGAAAATCCGGAGGACCGAATT.bam  | cut -f3 | sort | uniq -c
     42 chr6
     12 scaf_107
     10 scaf_114
      6 scaf_126
     10 scaf_139
      9 scaf_174
      5 scaf_181
      2 scaf_183
      8 scaf_194
     10 scaf_214
      9 scaf_219
      9 scaf_223
      9 scaf_224
      9 scaf_228
      9 scaf_229
      8 scaf_237
      9 scaf_241
      8 scaf_246
      7 scaf_259
      4 scaf_273
      7 scaf_275
      8 scaf_298
      2 scaf_332
      7 scaf_348
      3 scaf_350
      7 scaf_362
      7 scaf_370
      6 scaf_398
      6 scaf_412
      6 scaf_461
      5 scaf_463
     17 scaf_48
      4 scaf_538
      5 scaf_585
      5 scaf_604
      4 scaf_692
     12 scaf_77
     13 scaf_82
     11 scaf_88
```

## B73 Koren

Near telomere-to-telomere (T2T) assembly of B73 was published in [Koren
et al 2024](http://genome.cshlp.org/content/34/11/1919). This assembly
is based ONT Duplex data.

``` bash

# Download assembly
https://obj.umiacs.umd.edu/marbl_publications/duplex/Zea_mays_B73/asm.fasta

mv asm.fasta B73_T2T.fa 

samtools faidx B73_T2T.fa

cut -f1,2 B73_T2T.fa.fai
chr1    309607410
chr10   152523392
chr2    244512530
chr5    229358312
chr6    196398069
chr6_un1        1568390
chr6_un2        192809
chr6_un3        254180
chr6_un4        113172
chr7    209623059
chr8    204097842
chr9    169207087
chrChrloroplast 141779
chrMitochondia  569628
chrrDNA 8794
chr4    250373149
chr3_v2 238043907
```

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/B73_Koren/annotation_infernal

#!/bin/bash
#
#SBATCH --job-name=cmsearch
#SBATCH --partition=scc-cpu
#SBATCH --nodes=1
#SBATCH --mem=32Gb
#SBATCH --cpus-per-task=8
#SBATCH --output=slurm/%x-%j.out
#SBATCH --error=slurm/%x-%j.err
#SBATCH --time=48:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load miniforge3

source activate infernal

input_fasta="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_T2T_Koren_2024/B73_T2T.fa"
prefix_output="B73_T2T"

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_25S_subunits.tblout \
  -o ${prefix_output}_25S_subunits.out \
  ~/Rfam/rDNA_25S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_18S_subunits.tblout \
  -o ${prefix_output}_18S_subunits.out \
  ~/Rfam/rDNA_18S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_5_8S_subunits.tblout \
  -o ${prefix_output}_5_8S_subunits.out \
  ~/Rfam/rDNA_5_8S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_5S_subunits.tblout \
  -o ${prefix_output}_5S_subunits.out \
  ~/Rfam/rDNA_5S.cm \
  $input_fasta
```

``` bash

bash ~/SCRIPTS/diverse/infernal_to_gff.sh  B73_T2T_18S_subunits.tblout 18S_rRNA > B73_T2T_18S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh  B73_T2T_25S_subunits.tblout 25S_rRNA > B73_T2T_25S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh  B73_T2T_5_8S_subunits.tblout 5_8S_rRNA > B73_T2T_5_8S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh  B73_T2T_5S_subunits.tblout 5S_rRNA > B73_T2T_5S_subunits.gff

cat *gff |  sort -k1,1 -k4,4n >  B73_T2T_rRNA.gff
```

### NOR coordinates

Based on JBrowse visualization of B73_T2T_rRNA.gff on chr6, the NOR is
located at chr6:30750000-37600000 (6.85 Mb) and RegionA is located at
chr6:31600000-34720000 (3.12 Mb).

``` bash
echo -e "chr6\t30750000\t37600000" > NOR_B73_T2T.bed
echo -e "chr6\t31600000\t34720000" > RegionA_B73_T2T.bed
```

``` r
chr <- c("chr6")
start <- c("1")
end <- c("196398069")
chromoMap_file <- data.frame(chr, as.integer(start), as.integer(end))

NOR <- data.frame(V1=c("NOR"),
V2=c("chr6"),
V3=as.integer(30750000),
V4=as.integer(37600000),
V5=c("NOR"))

chromoMap(list(chromoMap_file), list(NOR), segment_annotation = TRUE)
```

![](images/chromomap_NOR_B73_T2T_Koren.png)

### A/T polymorphisms

Check how many copies of each types in NOR and scaffolds

> A allele CTTGAAAATCCGGAGGACCGAATA T allele CTTGAAAATCCGGAGGACCGAATT

Check A/T polymorphism

``` bash
# Create index of chr + scaff
bowtie-build -f B73_T2T.fa B73_T2T

index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_T2T_Koren_2024/B73_T2T"

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/B73_Koren

# Analysis allele A

bowtie -x $index -S -a -v 0 -c CTTGAAAATCCGGAGGACCGAATA | samtools sort | samtools view -F 4 -o kmer_CTTGAAAATCCGGAGGACCGAATA.bam
# reads processed: 1
# reads with at least one alignment: 1 (100.00%)
# reads that failed to align: 0 (0.00%)
Reported 419 alignments

samtools view kmer_CTTGAAAATCCGGAGGACCGAATA.bam | grep "chr6" | wc -l
418

samtools view kmer_CTTGAAAATCCGGAGGACCGAATA.bam | grep "chr6_un" | wc -l
220

samtools view kmer_CTTGAAAATCCGGAGGACCGAATA.bam  | cut -f3 | sort | uniq -c
      1 chr10
    198 chr6
    177 chr6_un1
     22 chr6_un2
      8 chr6_un3
     13 chr6_un4

# Analysis allele T

bowtie -x $index -S -a -v 0 -c CTTGAAAATCCGGAGGACCGAATT | samtools sort | samtools view -F 4 -o kmer_CTTGAAAATCCGGAGGACCGAATT.bam

# reads processed: 1
# reads with at least one alignment: 1 (100.00%)
# reads that failed to align: 0 (0.00%)
Reported 25 alignments


samtools view kmer_CTTGAAAATCCGGAGGACCGAATT.bam | grep "chr6" | wc -l
24

samtools view kmer_CTTGAAAATCCGGAGGACCGAATT.bam | grep "chr6_un" | wc -l
21

samtools view kmer_CTTGAAAATCCGGAGGACCGAATT.bam  | cut -f3 | sort | uniq -c
      3 chr6
     21 chr6_un3
      1 chrrDNA
```

``` bash

# Get chr6 and chr6_un contigs
grep "chr6" B73_T2T_rRNA.complete.gff | grep "28S" | cut -f1 | sort | uniq > name_chr6.txt

seqkit grep -r -n -f name_chr6.txt B73_T2T.fa > B73_T2T_chr6.fa

srun -p scc-cpu --cpus-per-task=8 --mem=8G --time=01:00:00 bowtie-build \
  -f B73_T2T_chr6.fa B73_T2T_chr6 &

## Allele A
# Only chr6
bowtie -x B73_T2T_chr6 -a -v 0 -c CTTGAAAATCCGGAGGACCGAATA | grep -w "chr6" | wc -l
198

# Only chr6_un[1-4]
bowtie -x B73_T2T_chr6 -a -v 0 -c CTTGAAAATCCGGAGGACCGAATA | grep "chr6_un" | wc -l
220

## Allele T
# Only chr6
bowtie -x B73_T2T_chr6 -a -v 0 -c CTTGAAAATCCGGAGGACCGAATT | grep -w "chr6" | wc -l
3

# Only chr6_un[1-4]
bowtie -x B73_T2T_chr6 -a -v 0 -c CTTGAAAATCCGGAGGACCGAATT | grep "chr6_un" | wc -l
21

# Using whole genome
srun -p scc-cpu --cpus-per-task=8 --mem=8G --time=02:00:00 bowtie-build   -f B73_T2T.fa B73_T2T &

bowtie -x B73_T2T -a -v 0 -c CTTGAAAATCCGGAGGACCGAATA > /dev/null
# reads processed: 1
# reads with at least one alignment: 1 (100.00%)
# reads that failed to align: 0 (0.00%)
Reported 419 alignments

bowtie -x B73_T2T -a -v 0 -c CTTGAAAATCCGGAGGACCGAATT > /dev/null
# reads processed: 1
# reads with at least one alignment: 1 (100.00%)
# reads that failed to align: 0 (0.00%)
Reported 25 alignments
```

For this B73 assembly, we get 418 28S copies with the A allele (95%) and
24 copies with the T allele (5%), which is largely different from the
B73 NAM5 assembly (about 50-50).

It is very suspicious that so few copies with the T alleles were found
while SNP calling on WGS data seem to indicate a ratio of about 70% A
and 30% T ([Liu et al 2017](https://www.nature.com/articles/srep42444)).
I don’t trust the NOR of this B73 T2T assembly.

## Mo17 CAU2

A telomere-to-telomere assembly of Mo17 was released in 2023 with the
paper [Chen et al.,
2023](https://www.nature.com/articles/s41588-023-01419-6). This assembly
is named Zm-Mo17-REFERENCE-CAU-2.0.

``` bash
# Download Mo17 CAU 2 assembly
wget https://download.maizegdb.org/Zm-Mo17-REFERENCE-CAU-2.0/Zm-Mo17-REFERENCE-CAU-2.0.fa.gz

gunzip Zm-Mo17-REFERENCE-CAU-2.0.fa.gz
```

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/Mo17_CAU2/annotation_infernal

#!/bin/bash
#
#SBATCH --job-name=cmsearch
#SBATCH --partition=scc-cpu
#SBATCH --nodes=1
#SBATCH --mem=32Gb
#SBATCH --cpus-per-task=8
#SBATCH --output=slurm/%x-%j.out
#SBATCH --error=slurm/%x-%j.err
#SBATCH --time=48:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load miniforge3

source activate infernal

input_fasta="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/Mo17_T2T_Chen_2023/Zm-Mo17-REFERENCE-CAU-2.0.fa"

prefix_output="Mo17_CAU2"

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_25S_subunits.tblout \
  -o ${prefix_output}_25S_subunits.out \
  ~/Rfam/rDNA_25S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_18S_subunits.tblout \
  -o ${prefix_output}_18S_subunits.out \
  ~/Rfam/rDNA_18S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_5_8S_subunits.tblout \
  -o ${prefix_output}_5_8S_subunits.out \
  ~/Rfam/rDNA_5_8S.cm \
  $input_fasta

cmsearch \
  --cpu 8 \
  --cut_ga \
  --rfam \
  --nohmmonly \
  --tblout ${prefix_output}_5S_subunits.tblout \
  -o ${prefix_output}_5S_subunits.out \
  ~/Rfam/rDNA_5S.cm \
  $input_fasta
```

``` bash

bash ~/SCRIPTS/diverse/infernal_to_gff.sh  Mo17_CAU2_18S_subunits.tblout 18S_rRNA > Mo17_CAU2_18S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh  Mo17_CAU2_25S_subunits.tblout 25S_rRNA > Mo17_CAU2_25S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh  Mo17_CAU2_5_8S_subunits.tblout 5_8S_rRNA > Mo17_CAU2_5_8S_subunits.gff
bash ~/SCRIPTS/diverse/infernal_to_gff.sh  Mo17_CAU2_5S_subunits.tblout 5S_rRNA > Mo17_CAU2_5S_subunits.gff

cat *gff |  sort -k1,1 -k4,4n >  Mo17_CAU2_rRNA.gff
```

### NOR coordinates

The gff file `Mo17_CAU_2_rRNA.gff` can be loaded on a Jbrowse running
Mo17 CAU genome and the subunits can clearly be seed on chromosome 6:

Coordinates: chr6:17925000-44750000 (26,8 Mb)

``` bash
echo -e "chr6\t17925000\t44750000" > NOR_Mo17.bed
```

We can see 3 clusters of different positions

``` bash

# Size 8900056
echo -e "chr6\t17925000\t26825056\tcluster1\t.\t-" > NOR_Mo17_cluster1.bed

# Size 3420719
echo -e "chr6\t26825056\t30245775\tcluster2\t.\t+" > NOR_Mo17_cluster2.bed

# 14504225
echo -e "chr6\t30245775\t44750000\tcluster3\t.\t-" > NOR_Mo17_cluster3.bed

cat NOR_Mo17_cluster* > NOR_Mo17_clusters.bed
```

``` r
chr <- c("chr6")
start <- c("1")
end <- c("201729004")
centromere <- c("80000000")
chromoMap_file <- data.frame(chr, as.integer(start), as.integer(end), as.integer(centromere))

NOR <- data.frame(V1=c("NOR"),
V2=c("chr6"),
V3=as.integer(17925000),
V4=as.integer(44750000),
V5=c("NOR"))

chromoMap(list(chromoMap_file), list(NOR), segment_annotation = TRUE)
```

![](images/chromomap_NOR_Mo17_CAU2.png)

### A/T polymorphisms

Check how many copies of each types in NOR and scaffolds

> A allele CTTGAAAATCCGGAGGACCGAATA T allele CTTGAAAATCCGGAGGACCGAATT

``` bash

module load gcc bowtie

bowtie-build -f Zm-Mo17-REFERENCE-CAU-2.0.fa Mo17_CAU_2

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/Mo17_CAU2

index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/Mo17_T2T_Chen_2023/Mo17_CAU_2"

bowtie -x $index -S -a -v 0 -c CTTGAAAATCCGGAGGACCGAATA | samtools sort | samtools view -F 4 -o kmer_CTTGAAAATCCGGAGGACCGAATA.bam

samtools view kmer_CTTGAAAATCCGGAGGACCGAATA.bam | grep "chr6" | wc -l
2913

samtools view kmer_CTTGAAAATCCGGAGGACCGAATA.bam  | cut -f3 | sort | uniq -c
      1 chr10
   2913 chr6

bowtie -x $index -S -a -v 0 -c CTTGAAAATCCGGAGGACCGAATT| samtools sort | samtools view -F 4 -o kmer_CTTGAAAATCCGGAGGACCGAATT.bam
# reads processed: 1
# reads with at least one alignment: 0 (0.00%)
# reads that failed to align: 1 (100.00%)
No alignments
```

1.  

## WGS B73 data for A/T call

``` bash

srun -p ssc-cpu --time=00:20:00 seqkit pair --interleaved -1 R1.fastq -2 R2.fastq SRR447986.fastq

fastq="trimmed_fastq/B73_rep1.trimmed.fq.gz"
```

## Genes in the NOR B73 NAM5

``` bash

module load gcc bedtools2 bedops

# Download gene annotation B73 NAM5
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3

# Keep only genes
awk '$3=="gene"' Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3 > Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.genes.gff3

echo -e "chr6\t16737500\t23875000" > NOR.bed

bedtools intersect -a Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.genes.gff3 -b NOR.bed > NOR.gene.gff3

wc -l NOR.gene.gff3
180 NOR.gene.gff3

# Get gene ID
cut -f9 NOR.gene.gff3 | cut -d";" -f1 | cut -d"=" -f2 | sort | uniq > NOR.gene.id

# Create a R vector
bash list_to_rvector.sh NOR.gene.id
```

``` r
list_genes_NOR <- c("Zm00001eb261960", "Zm00001eb261970", "Zm00001eb261980", "Zm00001eb261990", "Zm00001eb262000", "Zm00001eb262010", "Zm00001eb262020", "Zm00001eb262030", "Zm00001eb262040", "Zm00001eb262050", "Zm00001eb262060", "Zm00001eb262070", "Zm00001eb262080", "Zm00001eb262090", "Zm00001eb262100", "Zm00001eb262120", "Zm00001eb262130", "Zm00001eb262140", "Zm00001eb262150", "Zm00001eb262160", "Zm00001eb262170", "Zm00001eb262180", "Zm00001eb262190", "Zm00001eb262200", "Zm00001eb262210", "Zm00001eb262220", "Zm00001eb262230", "Zm00001eb262240", "Zm00001eb262250", "Zm00001eb262260", "Zm00001eb262270", "Zm00001eb262280", "Zm00001eb262290", "Zm00001eb262300", "Zm00001eb262310", "Zm00001eb262320", "Zm00001eb262330", "Zm00001eb262340", "Zm00001eb262350", "Zm00001eb262360", "Zm00001eb262370", "Zm00001eb262380", "Zm00001eb262390", "Zm00001eb262400", "Zm00001eb262410", "Zm00001eb262430", "Zm00001eb262440", "Zm00001eb262450", "Zm00001eb262460", "Zm00001eb262520", "Zm00001eb262530", "Zm00001eb262540", "Zm00001eb262550", "Zm00001eb262560", "Zm00001eb262570", "Zm00001eb262580", "Zm00001eb262590", "Zm00001eb262600", "Zm00001eb262610", "Zm00001eb262630", "Zm00001eb262640", "Zm00001eb262650", "Zm00001eb262660", "Zm00001eb262670", "Zm00001eb262680", "Zm00001eb262690", "Zm00001eb262700", "Zm00001eb262710", "Zm00001eb262720", "Zm00001eb262730", "Zm00001eb262740", "Zm00001eb262750", "Zm00001eb262760", "Zm00001eb262770", "Zm00001eb262780", "Zm00001eb262790", "Zm00001eb262800", "Zm00001eb262810", "Zm00001eb262820", "Zm00001eb262840", "Zm00001eb262850", "Zm00001eb262860", "Zm00001eb262880", "Zm00001eb262890", "Zm00001eb262900", "Zm00001eb262910", "Zm00001eb262920", "Zm00001eb262930", "Zm00001eb262950", "Zm00001eb262970", "Zm00001eb262990", "Zm00001eb263000", "Zm00001eb263010", "Zm00001eb263020", "Zm00001eb263030", "Zm00001eb263040", "Zm00001eb263050", "Zm00001eb263060", "Zm00001eb263070", "Zm00001eb263090", "Zm00001eb263100", "Zm00001eb263120", "Zm00001eb263140", "Zm00001eb263150", "Zm00001eb263160", "Zm00001eb263180", "Zm00001eb263190", "Zm00001eb263200", "Zm00001eb263210", "Zm00001eb263220", "Zm00001eb263240", "Zm00001eb263250", "Zm00001eb263270", "Zm00001eb263280", "Zm00001eb263290", "Zm00001eb263300", "Zm00001eb263310", "Zm00001eb263320", "Zm00001eb263340", "Zm00001eb263350", "Zm00001eb263360", "Zm00001eb263370", "Zm00001eb263380", "Zm00001eb263390", "Zm00001eb263410", "Zm00001eb263420", "Zm00001eb263430", "Zm00001eb263440", "Zm00001eb263450", "Zm00001eb263460", "Zm00001eb263470", "Zm00001eb263480", "Zm00001eb263490", "Zm00001eb263500", "Zm00001eb263510", "Zm00001eb263520", "Zm00001eb263530", "Zm00001eb263540", "Zm00001eb263550", "Zm00001eb263570", "Zm00001eb263580", "Zm00001eb263590", "Zm00001eb263610", "Zm00001eb263620", "Zm00001eb263630", "Zm00001eb263640", "Zm00001eb263650", "Zm00001eb263660", "Zm00001eb263670", "Zm00001eb263680", "Zm00001eb263690", "Zm00001eb263700", "Zm00001eb263710", "Zm00001eb263720", "Zm00001eb263730", "Zm00001eb263740", "Zm00001eb263750", "Zm00001eb263760", "Zm00001eb263780", "Zm00001eb263790", "Zm00001eb263800", "Zm00001eb263830", "Zm00001eb263860", "Zm00001eb263880", "Zm00001eb263890", "Zm00001eb263900", "Zm00001eb263910", "Zm00001eb263920", "Zm00001eb263930", "Zm00001eb263940", "Zm00001eb263960", "Zm00001eb263970", "Zm00001eb263980", "Zm00001eb264000", "Zm00001eb264010", "Zm00001eb264020", "Zm00001eb264030", "Zm00001eb264040", "Zm00001eb264050", "Zm00001eb264060")

saveRDS(list_genes_NOR, "data/annotations/list_genes_NOR.Rds")
```

## RegionA analysis

The RegionA was described by [Huang et al
2021](https://doi.org/10.1186/s13059-021-02448-2) as a 2.9 Mb
presence/absence variation (PAV) that is found in B73 but not in Mo17.
RegionA can be used for genotyping our NIL material to ensure that the
NOR introgression is present.

By visualizing rDNA copies on JBrowse based on barrnap annotation of B73
NAM5 assembly, one can see a gap round chr6:17943647..20830948 with no
rDNA subunits annotated.

``` bash

# NOR coordinates
echo -e "chr6\t16737500\t23875000" > NOR.bed

# regionA coordinates
echo -e "chr6\t17943647\t20830948" > regionA.bed

# Coordinates of a gene present in regionA and used for PCR NOR genotyping
echo -e "chr6\t20726343\t20735703" > Zm00001eb263160.bed
```

Load these three bed files on JBrowse (B73 NAM5 annotation) and the
barrnap rDNA annotation gff file `B73_NAM5_rRNA.gff`:

![](images/snapshot_JBrowse_regionA.png)

### Genes present in RegionA

We can retrieve the genes present in RegionA:

``` bash

module load gcc bedtools2 bedops

cd /mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5

# Download gene annotation B73 NAM5
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3

# Keep only genes
awk '$3=="gene"' Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3 > Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.genes.gff3

# regionA coordinates
echo -e "chr6\t17943647\t20830948" > regionA.bed

bedtools intersect -a Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.genes.gff3 -b regionA.bed > regionA.gene.gff3

wc -l regionA.gene.gff3
56 regionA.gene.gff3

# Get gene ID
cut -f9 regionA.gene.gff3 | cut -d";" -f1 | cut -d"=" -f2 | sort | uniq > regionA.gene.id

# Create a R vector
bash list_to_rvector.sh regionA.gene.id
```

``` r
# Put in R vector
list_genes_regionA <- c("Zm00001eb262530", "Zm00001eb262540", "Zm00001eb262550", "Zm00001eb262560", "Zm00001eb262570", "Zm00001eb262580", "Zm00001eb262590", "Zm00001eb262600", "Zm00001eb262610", "Zm00001eb262630", "Zm00001eb262640", "Zm00001eb262650", "Zm00001eb262660", "Zm00001eb262670", "Zm00001eb262680", "Zm00001eb262690", "Zm00001eb262700", "Zm00001eb262710", "Zm00001eb262720", "Zm00001eb262730", "Zm00001eb262740", "Zm00001eb262750", "Zm00001eb262760", "Zm00001eb262770", "Zm00001eb262780", "Zm00001eb262790", "Zm00001eb262800", "Zm00001eb262810", "Zm00001eb262820", "Zm00001eb262840", "Zm00001eb262850", "Zm00001eb262860", "Zm00001eb262880", "Zm00001eb262890", "Zm00001eb262900", "Zm00001eb262910", "Zm00001eb262920", "Zm00001eb262930", "Zm00001eb262950", "Zm00001eb262970", "Zm00001eb262990", "Zm00001eb263000", "Zm00001eb263010", "Zm00001eb263020", "Zm00001eb263030", "Zm00001eb263040", "Zm00001eb263050", "Zm00001eb263060", "Zm00001eb263070", "Zm00001eb263090", "Zm00001eb263100", "Zm00001eb263120", "Zm00001eb263140", "Zm00001eb263150", "Zm00001eb263160", "Zm00001eb263180")

saveRDS(list_genes_regionA, "data/annotations/list_genes_regionA.Rds")
write(list_genes_regionA, "data/annotations/list_genes_regionA.txt")
```

### Genes in NOR genes without not in RegionA genes

I have 56 genes in RegionA and 182 in the NOR so I should theoretically
have 182-56=126 genes that are in the NOR but not RegionA

``` r
list_genes_regionA <- readRDS("data/annotations/list_genes_regionA.Rds")

list_genes_NOR <- readRDS("data/annotations/list_genes_NOR.Rds")

list_genes_NOR_wo_RegionA <- setdiff(list_genes_NOR, list_genes_regionA)

saveRDS(list_genes_NOR_wo_RegionA, "data/annotations/list_genes_NOR_wo_RegionA.Rds")
```

## GO analysis NOR genes and RegionA

### NOR genes

``` r
list_genes_NOR <- readRDS("data/annotations/list_genes_NOR.Rds")

lp <- perform_GO(list_genes_NOR)

lp[[4]]
```

![](images/GO_NOR_genes.png)

### RegionA genes

``` r
list_genes_regionA <- readRDS("data/annotations/list_genes_regionA.Rds")

lp <- perform_GO(list_genes_regionA)

lp[[4]]
```

![](images/GO_NOR_RegionA.png)

### NOR genes w/o RegionA genes

``` r
list_genes_NOR_wo_RegionA <- readRDS("data/annotations/list_genes_NOR_wo_RegionA.Rds")

lp <- perform_GO(list_genes_NOR_wo_RegionA)

lp[[4]]
```

![](images/GO_NOR_wo_RegionA.png) \#.

# Phenotypic analysis growth chamber

Seedling phenotyping was performed on plants grown in growth chamber set
at a constant temperature of 22°C and 60% relative humidity. Lighting
was provided 16 hours per day by ceramic metal halide lamps (400W
MT400DL/BH, DHLicht, Germany) coupled with two LEDtubes (Philips MASTER
LEDtube, 4000 K, 60W) for a total PPFD of 200-270 umol/m2/s at plant
canopy. Seedlings were grown within trays of 35 pots (6x6cm cylinders of
170 cm3 each) filled with soil substrate (Hawita Typ T, Lauterbach,
Germany). Trays were watered manually by below with distilled water when
soil started drying out and no additional fertilization was provided.
Plant height was measured 4, 7, 10, 13, 16, 19, and 22 days after sowing
with a ruler from the ground level to the tip of the longest leaf.

``` r
df <- read.delim("data/phenotyping/data_phenotyping_growth_chamber.txt", stringsAsFactors = T, dec = ",")

# Transform data in long format
long_df <- df %>% gather(DAS, height, DAS4:DAS22)

# Turn DAS into factor
long_df$DAS <- as.factor(long_df$DAS)

# Order DAS
long_df$DAS <- factor(long_df$DAS, levels = c("DAS4", "DAS7", "DAS10", "DAS13", "DAS16", "DAS19", "DAS22"), ordered = T)

long_df$line <- factor(long_df$line, levels = c("B73", "Mo17", "b015", "b131", "b172", "m047", "B73xMo17", "B73xb015", "b131xB73", "B73xb172", "b172xB73", "m047xMo17"), ordered = T)

# Order groups
long_df$group <- factor(long_df$group, levels = c("B73", "Mo17", "B73xMo17", "B73_NIL", "B73_NIL_cross", "Mo17_NIL", "Mo17_NIL_cross"), ordered = T)

# Order categories
long_df$category <- factor(long_df$category, levels = c("B73", "Mo17", "B73xMo17", "b015", "b131", "b172", "m047"), ordered = T)

long_df$NOR <- factor(long_df$NOR, levels = c("homozygous", "heterozygous"))

long_df$height <- as.numeric(long_df$height)

saveRDS(long_df, "data/phenotyping/data_phenotyping_growth_chamber.Rds")
```

## Summary 13 DAS

``` r
df <- readRDS("data/phenotyping/data_phenotyping_growth_chamber.Rds")

df_DAS13 <- df %>% filter(DAS=="DAS13")

MPV <- (mean(df_DAS13[df_DAS13$line=="B73", ]$height) + mean(df_DAS13[df_DAS13$line=="Mo17", ]$height))/2
```

``` r
col <- c("#d95f02", "#1b9e77")

ggboxplot(df_DAS13,
  x = "line", y = "height", color = "NOR",
  ylab = "Plant height (cm)", xlab = "Genotype", add = "dotplot",
  palette = col, add.params = list(size = 0.8, alpha = 0.2), outlier.shape = NA
) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Plant height at 13 DAS") + theme(plot.title = element_text(hjust = 0.5)) +
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black") + expand_limits(y = 0) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format())
```

![](images/plant_height_DAS13.png)

### By experiment

``` r
df <- readRDS("data/phenotyping/data_phenotyping_growth_chamber.Rds")

df_DAS13 <- df %>% filter(DAS=="DAS13")

col <- c("#1b9e77", "#d95f02", "#7570b3")

MPV <- (mean(df_DAS13[df_DAS13$line=="B73", ]$height) + mean(df_DAS13[df_DAS13$line=="Mo17", ]$height))/2

ggboxplot(df_DAS13, "line", "height",
  color = "experiment", add = "dotplot",
  xlab = "genotype", ylab = "Plant height in cm", title = "Plant height 13 days after sowing across the 3 experiments",
  palette = col,
  add.params = list(size = 0.7, alpha = 0.2), outlier.shape = NA
) + theme_bw() +
  rotate_x_text(45) + expand_limits(y = 0) + theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) + geom_hline(yintercept = MPV, linetype = "dashed", color = "black") +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/plant_height_DAS13_by_experiment.png)

### Comparison heterozygous and homozygous NORs - 13DAS

### B73xMo17

``` r
df_sub <- df_DAS13 %>% filter(category %in% c("Mo17", "B73","B73xMo17"))

# Uses the mixed model to adjust for confounding factors experiment
model <- lmer(height ~ NOR +
                (1 | experiment),
              data = df_sub)

# Compares genotype means on an equal footing
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)

#plot(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -10.5 1.03 86 -10.256 <0.0001

    Degrees-of-freedom method: kenward-roger 

### B73xb015

``` r
df_sub <- df_DAS13 %>% filter(category %in% c("b015", "B73","B73xb015"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height ~ NOR +
                (1 | experiment),
              data = df_sub)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)

#plot(emm)
```

    contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous     -4.2 1.19 86  -3.533  0.0007

    Degrees-of-freedom method: kenward-roger 

### b131xB73

``` r
df_sub <- df_DAS13 %>% filter(category %in% c("b131", "B73","b131xB73"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height ~ NOR +
                (1 | experiment),
              data = df_sub)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)

#plot(emm)
```

     contrast                  estimate    SE df t.ratio p.value
     homozygous - heterozygous    -5.93 0.958 86  -6.192 <0.0001

    Degrees-of-freedom method: kenward-roger 

### b172xB73

``` r
df_sub <- df_DAS13 %>% filter(category %in% c("b172", "B73","b172xB73"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height ~ NOR +
                (1 | experiment),
              data = df_sub)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)

#plot(emm)
```

     contrast                  estimate    SE  df t.ratio p.value
     homozygous - heterozygous    -3.92 0.678 116  -5.780 <0.0001

    Degrees-of-freedom method: kenward-roger 

### B73xb172

``` r
df_sub <- df_DAS13 %>% filter(category %in% c("b172", "B73","B73xb172"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height ~ NOR +
                (1 | experiment),
              data = df_sub)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)

#plot(emm)
```

     contrast                  estimate    SE  df t.ratio p.value
     homozygous - heterozygous    -3.92 0.678 116  -5.780 <0.0001

    Degrees-of-freedom method: kenward-roger 

### m047xMo17

``` r
df_sub <- df_DAS13 %>% filter(category %in% c("m047", "Mo17","m047xMo17"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height ~ NOR +
                (1 | experiment),
              data = df_sub)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)

#plot(emm)
```

     contrast                  estimate   SE   df t.ratio p.value
     homozygous - heterozygous    -10.1 1.21 72.5  -8.322 <0.0001

    Degrees-of-freedom method: kenward-roger 

## Summary Heterosis

``` r
df_DAS13 <- df %>% filter(DAS=="DAS13")

# Function to calculate MPV
calculate_heterosis <- function(P1, P2, F1, phenotype, df){
  index_phenotype <-  which(grepl(phenotype, colnames(df)))
  MPV = ((mean(unlist(df[df$line==P1,][index_phenotype]))+mean(unlist(df[df$line==P2,][index_phenotype])))/2)
  F1 = mean(unlist(df[df$line==F1,][index_phenotype]))
  return((F1-MPV)/MPV)
}

# Create empty dataframe
df_MPH = data.frame(matrix(vector(), 6, 2,
                       dimnames=list(c(), c("hybrid","MPH_height")))
)

df_MPH$hybrid <- c("B73xMo17",
                                                "B73xb015",
                                                "b131xB73",
                                                "B73xb172",
                                                "b172xB73",
                                                "m047xMo17")

df_MPH$hybrid <- factor(df_MPH$hybrid, levels=c("B73xMo17",
                                                "B73xb015",
                                                "b131xB73",
                                                "B73xb172",
                                                "b172xB73",
                                                "m047xMo17"), ordered=T)

# Calculate MPV for each hybrid
MPH_height <- list()
MPH_height[1] <- calculate_heterosis("B73", "Mo17", "B73xMo17", "height", df_DAS13)
MPH_height[2] <- calculate_heterosis("B73", "b015", "B73xb015", "height", df_DAS13)
MPH_height[3] <- calculate_heterosis("B73", "b131", "b131xB73", "height", df_DAS13)
MPH_height[4] <- calculate_heterosis("B73", "b172", "B73xb172", "height", df_DAS13)
MPH_height[5] <- calculate_heterosis("B73", "b172", "b172xB73", "height", df_DAS13)
MPH_height[6] <- calculate_heterosis("Mo17", "m047", "m047xMo17", "height", df_DAS13)

df_MPH$MPH_height <- unlist(MPH_height)
```

``` r
ggbarplot(df_MPH,
  x = "hybrid", y = "MPH_height",
  fill = "#B3B3B3", 
  color="black",
  position = position_dodge(0.9),
  ylab = "Mid-parent heterosis (%)",
  xlab = "Cross", title = "Mid-parent heterosis for plant height at 13 DAS"
) +
  geom_text(aes(label = round(MPH_height * 100, digits = 1)),
  vjust = 1.5,
  position = position_dodge(width = 0.9)
  ) +
  geom_hline(yintercept = 0, color = "black") +
  theme_bw() +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5))
```

![](images/MPH_plant_height_13DAS.png)

``` r
df_MPH
```

| hybrid    | MPH_height |
|-----------|------------|
| B73xMo17  | 0.4149517  |
| B73xb015  | 0.1652996  |
| b131xB73  | 0.2206311  |
| B73xb172  | 0.2023992  |
| b172xB73  | 0.0853785  |
| m047xMo17 | 0.4570060  |

# Phenotypic analysis field trials

Field trials were led in years in years 2022, 2024, and 2025 at the
Reinshof experimental station (Göttingen, Germany). Seeds were sown mid
May and plants harvested end of November. Each genotype was grown in 6
blocks, with 6 to 15 plants each. The values of plant height at
flowering were taken from one representative plant for each block. Plots
were harvested individually, the humidity of the grains was measured and
the weight was adjusted at 14% standardized moisture content and divided
by the number of plants per plot to obtain a yield value in grain weight
(at 14% humidity) per plant. \## Experimental design

Each block contains from 6 to 15 plants and each genotype is planted in
6 blocks. Field trials were performed in the experimental station of
Reinshof (Goettingen, Germany) following standard agronomical practices
for maize.

### 2022

![](images/field_plan_2022.png)

### 2024

NILs and parental genotypes grown in 2024 in Shelter of Göttingen. Sown
on 15.05.2024 and harvested on 26.11.2024.

![](images/field_plan_2024.png)

### 2025

![](images/field_plan_2025.png)

## Data

``` r
field_data <- read.table("data/phenotyping/data_field_trials.txt", header = T)

field_data$genotype <- factor(field_data$genotype, 
                              levels = c("B73", "Mo17", "b015", "b131", "b172",
                                         "m047","B73xMo17", "B73xb015", "b015xB73", 
                                         "B73xb131", "b131xB73", "B73xb172",
                                         "b172xB73", "Mo17xm047","m047xMo17"))


field_data$category <- factor(field_data$category, 
                              levels = c("B73", "Mo17", "B73xMo17", 
                                         "b015","b131","b172","m047"))

field_data$WH <- as.factor(field_data$WH)
field_data$year <- as.factor(field_data$year)
field_data$NOR <- factor(field_data$NOR, 
                         levels = c("homozygous","heterozygous"))

saveRDS(field_data, "data/phenotyping/field_data.Rds")
```

## Plant height at flowering

### Summary by genotype

``` r
field_data <- readRDS("data/phenotyping/field_data.Rds")

MPV <- (mean(field_data[field_data$genotype=="B73",]$height_at_flowering) + mean(field_data[field_data$genotype=="Mo17",]$height_at_flowering))/2

# Color coding
col <- c("#d95f02", "#1b9e77")

field_data %>% ggboxplot(
  x = "genotype", y = "height_at_flowering",
  color = "NOR", ylab = "Plant height at flowering (cm)",
  xlab = "Genotype", add = "dotplot", palette = col,
  add.params = list(size = 0.7, alpha = 0.2), outlier.shape = NA
) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Plant height at flowering") +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black") + theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/plant_height_at_flowering.png)

### By year

``` r
col=c("#1b9e77","#d95f02","#7570b3")

MPV <- (mean(field_data[field_data$genotype=="B73",]$height_at_flowering) + mean(field_data[field_data$genotype=="Mo17",]$height_at_flowering))/2

ggboxplot(field_data, "genotype", "height_at_flowering",
  color = "year", add = "dotplot",
  xlab = "genotype", ylab = "Plant height (cm)", title = "Plant height at flowering across 3 years",
  palette = col,
  add.params = list(size = 0.7, alpha = 0.2), outlier.shape = NA
) + theme_bw() + geom_hline(yintercept = MPV, linetype = "dashed", color = "black") +
  rotate_x_text(45) + theme(plot.title = element_text(hjust = 0.5)) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/plant_height_at_flowering_across_years.png)

#### 2022

``` r
field_data <- readRDS("data/phenotyping/field_data.Rds")

field_data_sub <- field_data %>% filter(year=="2022")
  
  
MPV <- (mean(field_data_sub[field_data_sub$genotype=="B73",]$height_at_flowering) + mean(field_data_sub[field_data_sub$genotype=="Mo17",]$height_at_flowering))/2

# Color coding
col <- c("#d95f02", "#1b9e77")

field_data_sub %>% ggboxplot(x = "genotype", y = "height_at_flowering", 
                         color = "NOR", ylab = "Height at flowering (cm)", 
                         xlab = "Genotype", add = "dotplot", palette = col,
                         add.params = list(size=0.7, alpha = 0.2), outlier.shape = NA) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  ggtitle("Height at flowering (cm) - 2022") + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black", lwd=0.8) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/plant_height_at_flowering_2022.png)

#### 2024

``` r
field_data <- readRDS("data/phenotyping/field_data.Rds")

field_data_sub <- field_data %>% filter(year=="2024")
  
  
MPV <- (mean(field_data_sub[field_data_sub$genotype=="B73",]$height_at_flowering) + mean(field_data_sub[field_data_sub$genotype=="Mo17",]$height_at_flowering))/2

# Color coding
col <- c("#d95f02", "#1b9e77")

field_data_sub %>% ggboxplot(x = "genotype", y = "height_at_flowering", 
                         color = "NOR", ylab = "Height at flowering (cm)", 
                         xlab = "Genotype", add = "dotplot", palette = col,
                         add.params = list(size=0.7, alpha = 0.2), outlier.shape = NA) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  ggtitle("Height at flowering (cm) - 2024") + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black", lwd=0.8) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/plant_height_at_flowering_2024.png)

#### 2025

``` r
field_data <- readRDS("data/phenotyping/field_data.Rds")

field_data_sub <- field_data %>% filter(year=="2025")
  
  
MPV <- (mean(field_data_sub[field_data_sub$genotype=="B73",]$height_at_flowering) + mean(field_data_sub[field_data_sub$genotype=="Mo17",]$height_at_flowering))/2

# Color coding
col <- c("#d95f02", "#1b9e77")

field_data_sub %>% ggboxplot(x = "genotype", y = "height_at_flowering", 
                         color = "NOR", ylab = "Height at flowering (cm)", 
                         xlab = "Genotype", add = "dotplot", palette = col,
                         add.params = list(size=0.7, alpha = 0.2), outlier.shape = NA) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  ggtitle("Height at flowering (cm) - 2025") + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black", lwd=0.8) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/plant_height_at_flowering_2025.png)

### B73xMo17

``` r
df <- field_data %>% filter(category %in% c("Mo17", "B73","B73xMo17"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -60.3 4.49 49 -13.449  <.0001

    Degrees-of-freedom method: kenward-roger 

\### B73xb015

``` r
# Subset full dataset
df <- field_data %>% filter(genotype %in% c("b015", "B73","B73xb015"))

# Uses the mixed model to adjust for confounding factors (year)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE   df t.ratio p.value
     homozygous - heterozygous    -6.85 4.79 38.4  -1.430  0.1609

    Degrees-of-freedom method: kenward-roger 

### B73xb015

``` r
# Subset full dataset
df <- field_data %>% filter(genotype %in% c("b015", "B73","B73xb015"))

# Uses the mixed model to adjust for confounding factors (year)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE   df t.ratio p.value
     homozygous - heterozygous    -6.85 4.79 38.4  -1.430  0.1609

    Degrees-of-freedom method: kenward-roger 

### b015xB73

``` r
# Subset full dataset
df <- field_data %>% filter(genotype %in% c("b015", "B73","b015xB73"))

# Uses the mixed model to adjust for confounding factors (year)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE   df t.ratio p.value
     homozygous - heterozygous    -11.9 5.86 38.5  -2.030  0.0493

    Degrees-of-freedom method: kenward-roger

### B73xb131

``` r
df <- field_data %>% filter(genotype %in% c("b131", "B73","B73xb131"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -10.1 4.57 44  -2.202  0.0330

    Degrees-of-freedom method: kenward-roger 

### b131xB73

``` r
df <- field_data %>% filter(genotype %in% c("b131", "B73","b131xB73"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -10.8 4.63 44  -2.335  0.0242

    Degrees-of-freedom method: kenward-roger

### B73xb172

``` r
df <- field_data %>% filter(genotype %in% c("b172", "B73","B73xb172"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous      -21 3.68 51  -5.724 <0.0001

    Degrees-of-freedom method: kenward-roger 

### b172xB73

``` r
df <- field_data %>% filter(genotype %in% c("b172", "B73","b172xB73"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -21.6 3.52 49  -6.117 <0.0001

    Degrees-of-freedom method: kenward-roger 

### Mo17xm047

``` r
df <- field_data %>% filter(genotype %in% c("m047", "Mo17","Mo17xm047"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -3.95 5.56 44  -0.710  0.4812

    Degrees-of-freedom method: kenward-roger 

### m047xMo17

``` r
df <- field_data %>% filter(genotype %in% c("m047", "Mo17","m047xMo17"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(height_at_flowering ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -9.77 4.61 49  -2.120  0.0391

    Degrees-of-freedom method: kenward-roger 

### Heterosis plant height at flowering

``` r
# Function to calculate MPV
calculate_heterosis <- function(P1, P2, F1, phenotype, df){
  index_phenotype <-  which(grepl(phenotype, colnames(df)))
  MPV = ((mean(unlist(df[df$genotype==P1,][index_phenotype]))+mean(unlist(df[df$genotype==P2,][index_phenotype])))/2)
  F1 = mean(unlist(df[df$genotype==F1,][index_phenotype]))
  return((F1-MPV)/MPV)
}

# Create empty dataframe
df_MPH = data.frame(matrix(vector(), 9, 2,
                       dimnames=list(c(), c("hybrid", "MPH_height_at_flowering")))
)


df_MPH$hybrid <- c("B73xMo17","B73xb015",
                  "b015xB73","B73xb131",
                  "b131xB73","B73xb172",
                  "b172xB73","Mo17xm047",
                  "m047xMo17")

df_MPH$hybrid <- factor(df_MPH$hybrid, levels=c("B73xMo17","B73xb015",
                                                "b015xB73","B73xb131",
                                                "b131xB73","B73xb172",
                                                "b172xB73","Mo17xm047",
                                                "m047xMo17"), ordered=T)

# Calculate MPV for each hybrid

# Grain yield
# Height at flowering
MPH_height_at_flowering <- list()
MPH_height_at_flowering[1] <- calculate_heterosis("B73", "Mo17", "B73xMo17", "height_at_flowering", field_data)
MPH_height_at_flowering[2] <- calculate_heterosis("B73", "b015", "B73xb015", "height_at_flowering", field_data)
MPH_height_at_flowering[3] <- calculate_heterosis("B73", "b015", "b015xB73", "height_at_flowering", field_data)
MPH_height_at_flowering[4] <- calculate_heterosis("B73", "b131", "B73xb131", "height_at_flowering", field_data)
MPH_height_at_flowering[5] <- calculate_heterosis("B73", "b131", "b131xB73", "height_at_flowering", field_data)
MPH_height_at_flowering[6] <- calculate_heterosis("B73", "b172", "B73xb172", "height_at_flowering", field_data)
MPH_height_at_flowering[7] <- calculate_heterosis("B73", "b172", "b172xB73", "height_at_flowering", field_data)
MPH_height_at_flowering[8] <- calculate_heterosis("Mo17", "m047", "Mo17xm047", "height_at_flowering", field_data)
MPH_height_at_flowering[9] <- calculate_heterosis("Mo17", "m047", "m047xMo17", "height_at_flowering", field_data)

df_MPH$MPH_height_at_flowering <- unlist(MPH_height_at_flowering)

df_MPH_long <- df_MPH %>% gather(phenotype, MPH, MPH_height_at_flowering)

df_MPH_long$phenotype <- as.factor(df_MPH_long$phenotype)
```

``` r
ggbarplot(df_MPH_long,
  x = "hybrid", y = "MPH",
  ylab = "Mid-parent heterosis (%)",
  xlab = "Cross", title = "Mid-parent heterosis for plant height at flowering",
  fill = "grey", color = "black"
) +
  geom_text(aes(label = round(MPH * 100, digits = 1)),
    vjust = 1.5,
    position = position_dodge(width = 0.9)
  ) +
  geom_hline(yintercept = 0, color = "black") +
  theme_bw() +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5))
```

![](images/MPH_plant_height_flowering.png)

## Grain yield

All plots of 10-15 plants were collected, the moisture of the grain and
the grain mass was adjusted to 14.5% humidity and divided by the number
of plants per plot to get a mean value of grain per plant (in grams).

### Summary by genotype

``` r
field_data <- readRDS("data/phenotyping/field_data.Rds")

MPV <- (mean(field_data[field_data$genotype=="B73",]$grain_yield) + mean(field_data[field_data$genotype=="Mo17",]$grain_yield))/2

# Color coding
col <- c("#d95f02", "#1b9e77")

field_data %>% ggboxplot(
  x = "genotype", y = "grain_yield",
  color = "NOR", ylab = "Grain yield per plant (g)",
  xlab = "Genotype", add = "dotplot", palette = col,
  add.params = list(size = 0.7, alpha = 0.2), outlier.shape = NA
) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ggtitle("Grain yield") +
  theme(plot.title = element_text(hjust = 0.5)) +
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black") + theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/grain_yield_per_plant.png)

### By year

``` r
col=c("#1b9e77","#d95f02","#7570b3")

MPV <- (mean(field_data[field_data$genotype=="B73",]$grain_yield) + mean(field_data[field_data$genotype=="Mo17",]$grain_yield))/2


ggboxplot(field_data, "genotype", "grain_yield",
  color = "year", add = "dotplot",
  xlab = "genotype", ylab = "Grain yield per plant (g)", title = "Grain yield across 3 years",
  palette = col,
  add.params = list(size = 0.7, alpha = 0.2), outlier.shape = NA
) + theme_bw() + geom_hline(yintercept = MPV, linetype = "dashed", color = "black") +
  rotate_x_text(45) + theme(plot.title = element_text(hjust = 0.5)) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/grain_yield_across_years.png)

#### 2022

``` r
field_data <- readRDS("data/phenotyping/field_data.Rds")

field_data_sub <- field_data %>% filter(year=="2022")
  
  
MPV <- (mean(field_data_sub[field_data_sub$genotype=="B73",]$grain_yield) + mean(field_data_sub[field_data_sub$genotype=="Mo17",]$grain_yield))/2

# Color coding
col <- c("#d95f02", "#1b9e77")

field_data_sub %>% ggboxplot(x = "genotype", y = "grain_yield", 
                         color = "NOR", ylab = "Grain yield per plant (g)", 
                         xlab = "Genotype", add = "dotplot", palette = col,
                         add.params = list(size=0.7, alpha = 0.2), outlier.shape = NA) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  ggtitle("Grain yield per plant (g) - 2022") + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black", lwd=0.8) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/plant_grain_yield_2022.png)

#### 2024

``` r
field_data <- readRDS("data/phenotyping/field_data.Rds")

field_data_sub <- field_data %>% filter(year=="2024")
  
  
MPV <- (mean(field_data_sub[field_data_sub$genotype=="B73",]$grain_yield) + mean(field_data_sub[field_data_sub$genotype=="Mo17",]$grain_yield))/2

# Color coding
col <- c("#d95f02", "#1b9e77")

field_data_sub %>% ggboxplot(x = "genotype", y = "grain_yield", 
                         color = "NOR", ylab = "Grain yield per plant (g)", 
                         xlab = "Genotype", add = "dotplot", palette = col,
                         add.params = list(size=0.7, alpha = 0.2), outlier.shape = NA) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  ggtitle("Grain yield per plant (g) - 2024") + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black", lwd=0.8) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/plant_grain_yield_2024.png)

#### 2025

``` r
field_data <- readRDS("data/phenotyping/field_data.Rds")

field_data_sub <- field_data %>% filter(year=="2025")
  
  
MPV <- (mean(field_data_sub[field_data_sub$genotype=="B73",]$grain_yield) + mean(field_data_sub[field_data_sub$genotype=="Mo17",]$grain_yield))/2

# Color coding
col <- c("#d95f02", "#1b9e77")

field_data_sub %>% ggboxplot(x = "genotype", y = "grain_yield", 
                         color = "NOR", ylab = "Grain yield per plant (g)", 
                         xlab = "Genotype", add = "dotplot", palette = col,
                         add.params = list(size=0.7, alpha = 0.2), outlier.shape = NA) + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  ggtitle("Grain yield per plant (g) - 2025") + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  geom_hline(yintercept = MPV, linetype = "dashed", color = "black", lwd=0.8) +  theme(axis.text.x = element_text(color="black"), 
      axis.text.y = element_text(color="black"),
      axis.ticks = element_line(color = "black")) + 
      theme(plot.title = element_text(hjust = 0.5)) + 
      scale_y_continuous(labels = scales::comma_format()) + expand_limits(y = 0)
```

![](images/plant_grain_yield_2025.png)

### B73xMo17

``` r
df <- field_data %>% filter(category %in% c("Mo17", "B73","B73xMo17"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -60.3 4.49 49 -13.449  <.0001

    Degrees-of-freedom method: kenward-roger 

### B73xb015

``` r
# Subset full dataset
df <- field_data %>% filter(genotype %in% c("b015", "B73","B73xb015"))

# Uses the mixed model to adjust for confounding factors (year)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

### b015xB73

``` r
# Subset full dataset
df <- field_data %>% filter(genotype %in% c("b015", "B73","b015xB73"))

# Uses the mixed model to adjust for confounding factors (year)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate  SE df t.ratio p.value
     homozygous - heterozygous    -16.4 3.6 38  -4.562 <0.0001

    Degrees-of-freedom method: kenward-roger 

### B73xb131

``` r
df <- field_data %>% filter(genotype %in% c("b131", "B73","B73xb131"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE   df t.ratio p.value
     homozygous - heterozygous    -9.55 5.66 43.1  -1.687  0.0988

    Degrees-of-freedom method: kenward-roger 

### b131xB73

``` r
df <- field_data %>% filter(genotype %in% c("b131", "B73","b131xB73"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate  SE   df t.ratio p.value
     homozygous - heterozygous    -16.4 6.6 43.2  -2.486  0.0169

    Degrees-of-freedom method: kenward-roger 

### B73xb172

``` r
df <- field_data %>% filter(genotype %in% c("b172", "B73","B73xb172"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -17.3 7.96 51  -2.168  0.0348

    Degrees-of-freedom method: kenward-roger 

### b172xB73

``` r
df <- field_data %>% filter(genotype %in% c("b172", "B73","b172xB73"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -21.3 9.36 49  -2.276  0.0272

    Degrees-of-freedom method: kenward-roger 

### Mo17xm047

``` r
df <- field_data %>% filter(genotype %in% c("m047", "Mo17","Mo17xm047"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE   df t.ratio p.value
     homozygous - heterozygous    -2.74 7.96 43.4  -0.345  0.7319

    Degrees-of-freedom method: kenward-roger 

### m047xMo17

``` r
df <- field_data %>% filter(genotype %in% c("m047", "Mo17","m047xMo17"))

# Uses the mixed model to adjust for confounding factors (year, block)
model <- lmer(grain_yield ~ NOR +
                (1 | year),
              data = df)

# Compares genotype means on an equal footing
# Uses appropriate standard errors that reflect your field design
emm  <- emmeans(model, ~ NOR)

 # P-value
pairs(emm)
```

     contrast                  estimate   SE df t.ratio p.value
     homozygous - heterozygous    -11.7 6.51 49  -1.798  0.0783

    Degrees-of-freedom method: kenward-roger 

### Heterosis grain yield

``` r
# Function to calculate MPV
calculate_heterosis <- function(P1, P2, F1, phenotype, df){
  index_phenotype <-  which(grepl(phenotype, colnames(df)))
  MPV = ((mean(unlist(df[df$genotype==P1,][index_phenotype]))+mean(unlist(df[df$genotype==P2,][index_phenotype])))/2)
  F1 = mean(unlist(df[df$genotype==F1,][index_phenotype]))
  return((F1-MPV)/MPV)
}

# Create empty dataframe
df_MPH = data.frame(matrix(vector(), 9, 2,
                       dimnames=list(c(), c("hybrid", "MPH_grain_yield")))
)


df_MPH$hybrid <- c("B73xMo17","B73xb015",
                  "b015xB73","B73xb131",
                  "b131xB73","B73xb172",
                  "b172xB73","Mo17xm047",
                  "m047xMo17")


df_MPH$hybrid <- factor(df_MPH$hybrid, levels=c("B73xMo17","B73xb015",
                                                "b015xB73","B73xb131",
                                                "b131xB73","B73xb172",
                                                "b172xB73","Mo17xm047",
                                                "m047xMo17"), ordered=T)

# Calculate MPV for each hybrid

# Grain yield
# Height at flowering
MPH_grain_yield <- list()
MPH_grain_yield[1] <- calculate_heterosis("B73", "Mo17", "B73xMo17", "grain_yield", field_data)
MPH_grain_yield[2] <- calculate_heterosis("B73", "b015", "B73xb015", "grain_yield", field_data)
MPH_grain_yield[3] <- calculate_heterosis("B73", "b015", "b015xB73", "grain_yield", field_data)
MPH_grain_yield[4] <- calculate_heterosis("B73", "b131", "B73xb131", "grain_yield", field_data)
MPH_grain_yield[5] <- calculate_heterosis("B73", "b131", "b131xB73", "grain_yield", field_data)
MPH_grain_yield[6] <- calculate_heterosis("B73", "b172", "B73xb172", "grain_yield", field_data)
MPH_grain_yield[7] <- calculate_heterosis("B73", "b172", "b172xB73", "grain_yield", field_data)
MPH_grain_yield[8] <- calculate_heterosis("Mo17", "m047", "Mo17xm047", "grain_yield", field_data)
MPH_grain_yield[9] <- calculate_heterosis("Mo17", "m047", "m047xMo17", "grain_yield", field_data)

df_MPH$MPH_grain_yield <- unlist(MPH_grain_yield)

df_MPH_long <- df_MPH %>% gather(phenotype, MPH, MPH_grain_yield)

df_MPH_long$phenotype <- as.factor(df_MPH_long$phenotype)
```

``` r
ggbarplot(df_MPH_long,
    x = "hybrid", y = "MPH",
    ylab = "Mid-parent heterosis (%)",
    xlab = "Cross", title = "Mid-parent heterosis for grain yield",
     fill = "grey", color = "black"
  ) +
  geom_hline(yintercept = 0, color = "black") +
  theme_bw() +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5))
```

``` r
ggbarplot(df_MPH_long,
  x = "hybrid", y = "MPH",
  ylab = "Mid-parent heterosis (%)",
  xlab = "Cross", title = "Mid-parent heterosis for grain yield",
  fill = "grey", color = "black"
) +
  geom_text(aes(label = round(MPH * 100, digits = 1)),
    vjust = 1.5,
    position = position_dodge(width = 0.9)
  ) +
  geom_hline(yintercept = 0, color = "black") +
  theme_bw() +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5))
```

![](images/heterosis_grain_yield.png)

1.  

# RNA-seq analysis

## Data

NEBNext Ultra II Directional RNA Library Prep Kit (NEB \#E7760). Three
repetitions of each sample, paired-end reads (use the option
“rna-strandness RF” if using HISAT2 mapper).

![](images/library_structure_RNAseq.png)

``` bash
# Location fastq files
/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100
```

Add tables once the SRR numbers are available.

## Ressources

### Genes co-regulated genes with rRNAs (Li et al., 2018)

[Li et al 2018](https://genome.cshlp.org/content/28/10/1555) describes
1438 genes co-regulated with rRNAs but only 112 have an ID (AGPv4)
described in TableS7. Copy these IDs and search for the B73 NAM5
equivalent. I found 106 genes matching.

``` bash
# Get dictionary gene ID between B73 annotations

https://download.maizegdb.org/Pan-genes/B73_gene_xref/B73v3_to_B73v5.tsv

while read i; do 
  grep -w $i B73v3_to_B73v5.tsv
done < list_112.txt > list_112_translated.txt

cut -f2 list_112_translated.txt > list_112_translated_NAM5.txt
 
# Some ID have several NAM5 ID
sed 's/,/\n/g' list_112_translated_NAM5.txt | sed '/^$/d' > 112_genes_Li_2018_translation_v5_v3.txt

wc -l 112_genes_Li_2018_translation_v5_v3.txt
106 112_genes_Li_2018_translation_v5_v3.txt
```

#### GO enrichment

``` r
genes_Li_2018_translation_v5_v3 <- read.delim("data/annotations/112_genes_Li_2018_translation_v5_v3.txt", header=FALSE)

lp <- perform_GO(genes_Li_2018_translation_v5_v3$V1)

(lp[[1]] | lp[[2]] | lp[[3]])
```

![](images/GO_BP_Li_2018.png)

![](images/GO_MF_Li_2018.png)

![](images/GO_CC_Li_2018.png)

We find indeed many GO terms related to ribosomes.

### Genes Birdseye 2021

Retrieve geneID from Supplemental Table 1 (PDF,
<https://www.pnas.org/doi/suppl/10.1073/pnas.2109332118#supplementary-materials>)
and convert v4 to v5 geneID

``` bash

while read i; do 
  grep -w $i B73v4_to_B73v5.tsv
done < list_birdseye_2021_v4.txt | cut -f2 - > list_birdseye_2021_v5.txt

# Some ID have several NAM5 ID
sed -i 's/,/\n/g' list_birdseye_2021_v5.txt 
sed -i '/^$/d' list_birdseye_2021_v5.txt

wc -l list_birdseye_2021_v5.txt
58 list_birdseye_2021_v5.txt

bash list_to_rvector.sh list_birdseye_2021_v5.txt
```

``` r
list_birdseye_2021 <- c("Zm00001eb345040", "Zm00001eb346280", "Zm00001eb258070", "Zm00001eb331750", "Zm00001eb426530", "Zm00001eb426540", "Zm00001eb426560", "Zm00001eb426550", "Zm00001eb025350", "Zm00001eb046590", "Zm00001eb152010", "Zm00001eb195160", "Zm00001eb210370", "Zm00001eb415360", "Zm00001eb012130", "Zm00001eb297590", "Zm00001eb169360", "Zm00001eb172090", "Zm00001eb072370", "Zm00001eb103340", "Zm00001eb332630", "Zm00001eb333790", "Zm00001eb353650", "Zm00001eb364200", "Zm00001eb367450", "Zm00001eb212080", "Zm00001eb212090", "Zm00001eb222850", "Zm00001eb225380", "Zm00001eb231800", "Zm00001eb237980", "Zm00001eb255290", "Zm00001eb258190", "Zm00001eb308420", "Zm00001eb424280", "Zm00001eb001640", "Zm00001eb001840", "Zm00001eb008100", "Zm00001eb008910", "Zm00001eb013020", "Zm00001eb017180", "Zm00001eb043240", "Zm00001eb047510", "Zm00001eb054380", "Zm00001eb058750", "Zm00001eb063340", "Zm00001eb064130", "Zm00001eb064960", "Zm00001eb064950", "Zm00001eb287080", "Zm00001eb134780", "Zm00001eb157660", "Zm00001eb159080", "Zm00001eb383810", "Zm00001eb394520", "Zm00001eb395590", "Zm00001eb204010", "Zm00001eb388810")

saveRDS(list_birdseye_2021, "data/annotations/list_58_genes_birdseye_2021.Rds")
```

### Non-additively expressed genes Pitz 2025

Copy the table Dataset_S2 in supplementary Excel file from Pitz et al
2025 (New Phytologist)
<https://nph.onlinelibrary.wiley.com/doi/full/10.1111/nph.70128>

``` r
df_NAG_Pitz_2025_NP <- read.delim("data/annotations/list_NAG_Pitz_2025_NP.txt", stringsAsFactors = T)
  
# df_SPE_Pitz_2025_GB <- read.delim("data/annotations/list_SPE_Pitz_2025_GB.txt", stringsAsFactors = T)

# 1959 unique geneID
df_NAG_unique <- unique(df_NAG_Pitz_2025_NP$gene)

lp <- perform_GO(df_NAG_unique)

lp[[1]]

lp[[2]]

lp[[3]]
```

### 9 Housekeeping genes Lin et al 2014

Xu et al 2026 use 9 genes with housekeeping expression patterns. 9 AGPv4
geneID were given in Supp Figure 3:

Zm00001d010476 Zm00001d039138 Zm00001d045417 Zm00001d051879
Zm00001d006438 Zm00001d015962 Zm00001d002944 Zm00001d044172
Zm00001d036201

These genes were identified in an earlier paper (Lin et al 2014
<https://doi.org/10.1007/s11103-014-0246-1>):

> Among them, nine genes (2OG-Fe, CDK, DPP9, DUF, NAC, RPN, SGT1, UPF1
> and a hypothetical protein coding gene) were expressed in all 40 maize
> diverse genotypes tested covering 16 tissues at more than 20
> developmental stages under normal and stress conditions, implying
> these as being the most reliable reference genes.

Find the equivalent in NAM5 assembly.

``` bash

cd /p/git_repositories/NOR_NIL_heterosis/data/annotations

while read i; do 
  grep -w $i B73v4_to_B73v5.tsv
done < list_9_housekeeping_Xu_2026.txt | cut -f2 > list_9_housekeeping_Xu_2026_v5.txt

# Some ID have several NAM5 ID
sed -i 's/,/\n/g' list_9_housekeeping_Xu_2026_v5.txt 
sed -i '/^$/d' list_9_housekeeping_Xu_2026_v5.txt

bash list_to_rvector.sh list_9_housekeeping_Xu_2026_v5.txt

#c("Zm00001eb350890","Zm00001eb350900","Zm00001eb297070","Zm00001eb377750","Zm00001eb191020","Zm00001eb105540","Zm00001eb237090","Zm00001eb076610","Zm00001eb159420","Zm00001eb270840")
```

10 geneID found

Use the geneID v3 from the Lin 2014 paper (Table 3, column 2) to verify
we get the same v5 geneID at the end:

AGPv3 names:

GRMZM2G114098 GRMZM2G149286 GRMZM2G174572 GRMZM2G163888 GRMZM2G113950
GRMZM2G177273 GRMZM2G105019 GRMZM2G163444 GRMZM2G047204

``` bash
cd /p/git_repositories/NOR_NIL_heterosis/data/annotations

while read i; do 
  grep -w $i B73v3_to_B73v5.tsv
done < list_9_housekeeping_Lin_2014.txt | cut -f2 > list_9_housekeeping_Lin_2014_v5.txt

# Some ID have several NAM5 ID
sed -i 's/,/\n/g' list_9_housekeeping_Lin_2014_v5.txt 
sed -i '/^$/d' list_9_housekeeping_Lin_2014_v5.txt

cat list_9_housekeeping_Lin_2014_v5.txt
Zm00001eb377750
Zm00001eb350890
Zm00001eb350900
Zm00001eb237090
Zm00001eb297070
Zm00001eb191020
Zm00001eb076610
Zm00001eb159420
Zm00001eb105540
Zm00001eb270840

bash /p/git_repositories/NOR_NIL_heterosis/scripts/list_to_rvector.sh list_9_housekeeping_Lin_2014_v5.txt

c("Zm00001eb377750","Zm00001eb350890","Zm00001eb350900","Zm00001eb237090","Zm00001eb297070","Zm00001eb191020","Zm00001eb076610","Zm00001eb159420","Zm00001eb105540","Zm00001eb270840")
```

``` r
v5_names_lin_2014 <- c("Zm00001eb377750","Zm00001eb350890","Zm00001eb350900","Zm00001eb237090","Zm00001eb297070","Zm00001eb191020","Zm00001eb076610","Zm00001eb159420","Zm00001eb105540","Zm00001eb270840")

v5_names_xu_2026 <- c("Zm00001eb350890","Zm00001eb350900","Zm00001eb297070","Zm00001eb377750","Zm00001eb191020","Zm00001eb105540","Zm00001eb237090","Zm00001eb076610","Zm00001eb159420","Zm00001eb270840")

all(sort(v5_names_lin_2014)==sort(v5_names_xu_2026))
# [1] TRUE
```

Complete intersect between the two lists of 10 genes, as expected.

## Quality check fastq files

``` bash

#!/bin/bash
#
#SBATCH --job-name=fastqc
#SBATCH --partition=medium
#SBATCH --nodes=1
#SBATCH --mem=4Gb
#SBATCH --cpus-per-task=12
#SBATCH --output=output_fastqc/slurm.%A.%a.out
#SBATCH --error=output_fastqc/slurm.%A.%a.err
#SBATCH --partition=medium
#SBATCH --time=48:00:00
#SBATCH --array=1-72

module load fastqc

i=$(\ls -1 *gz | sed -n ${SLURM_ARRAY_TASK_ID}p)

fastqc -t 12 -o output_fastqc $i
```

1.  

## Introgression calling

Work done by Marion Pitz following [Pitz et al
2025](https://onlinelibrary.wiley.com/doi/abs/10.1111/nph.70128).

### Reference genome

B73 NAM5 is used as reference genome.

``` bash
wget ftp://ftp.ensemblgenomes.org/pub/plants/release-51/fasta/zea_mays/dna/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa.gz
```

### Get GTF file

This is gene annotation file.

``` bash
wget ftp://ftp.ensemblgenomes.org/pub/plants/release-51/gtf/zea_mays/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.gtf.gz
```

In other cases gene annotation file may require some processing like
uncompressing with gunzip, conversion to GTF format, change the names of
chromosomes to match the names in Fasta file.

``` bash
gunzip Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa.gz
gunzip Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.gtf.gz
```

### HISAT2 mapping

<https://daehwankimlab.github.io/hisat2/manual/>

### Genome index

SLURM can be used at HPC for threading, but not used here.

For HPC:

``` bash
module load spack-user 
module load hisat2/2.1.0 # load mapper
```

The protocol <https://www.nature.com/articles/nprot.2016.095#Tab1>
recommends to create a file for exons and splice sites before creating
the HISAT index. The two files generated by the Python scripts
hisat2_extract_exons.py and hisat2_extract_splice_sites.py are bed files
of the locations of splicing sites and exons and the corresponding
strand orientation.

``` bash

module load hisat2

# Get fasta file of the genome assembly from ensemblgenomes
wget http://ftp.ensemblgenomes.org/pub/plants/release-51/fasta/zea_mays/dna/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa.gz
gunzip Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa.gz

# Get gtf file from ensemblgenomes
wget http://ftp.ensemblgenomes.org/pub/plants/release-51/gtf/zea_mays/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.gtf.gz
gunzip Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.gtf.gz

# Download scripts to process the gtf file
wget https://raw.githubusercontent.com/DaehwanKimLab/hisat2/master/hisat2_extract_exons.py
wget https://raw.githubusercontent.com/DaehwanKimLab/hisat2/master/hisat2_extract_splice_sites.py


python hisat2_extract_exons.py Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.gtf > Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.exon

python hisat2_extract_splice_sites.py Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.gtf > Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.ss

# Run indexing
srun --time=48:00:00 --mem=200G --cpus-per-task=16 hisat2-build --ss Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.ss --exon Zea_mays.Zm-B73-REFERENCE-NAM-5.0.51.exon -f Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa B73_NAM5     
```

### Map reads, including exon and splicing site information

The libraries were made with the NEBNext Ultra II Directional RNA
Library Prep Kit (NEB \#E7760). Three repetitions of each sample,
paired-end reads (use the argument “–rna-strandness RF” in HISAT2).
<https://chipster.csc.fi/manual/library-type-summary.html>,
<https://www.youtube.com/watch?v=OoBITqzcy1Y> If strandness is unknown,
it can be guessed with “infer_experiment.py” using mapped read
information (bam/sam file).
<https://rseqc.sourceforge.net/#infer-experiment-py> Alternatively,
visual approach via IGV can be used - input bam files need to be sorted
and indexed.

``` bash

while read i; do
  read1="${i}_1.fq.gz"
  read2="${i}_2.fq.gz"
  output_name=$(basename $i | cut -d_ -f1-2)
  hisat2 -p 12 --rf --dta -x reference_genome/B73_NAM5 -1 $read1 -2 $read2 | samtools view -bS -F 4 - | samtools sort - -o mapped_bam/${output_name}.bam
  # Index bam file
  samtools index mapped_bam/${output_name}.bam
done <<<$(find raw_fastq -name "*fq.gz" | cut -d_ -f1-5 | sort | uniq)
```

### Keep only reads mapping to chromosomes 1-10

Keep only reads mapping to chromosomes 1-10 and discard reads mapping to
scaffolds.

``` bash

mkdir only_chr_bam

for i in *bam; do
  samtools view -b $i 1 2 3 4 5 6 7 8 9 10 > only_chr_bam/$i
done
```

### Map introgressions

Scripts available on <https://github.com/mpitz123/Genotyping_NILs>.

``` r
require(data.table)
require(dplyr)
require(ggplot2)

regions_all<-list()

for (i in 1:10) {
  read.csv(paste0("data/introgression_call/all_regions_", i, "_.csv"))->regions_all[[i]]
}

rbindlist(regions_all)->regions_all

#B73 "#0070c0ff" and red for Mo17 "#ff0000ff" 
  # 10 lines
regions_all%>%
  filter(!region%in%c("A/B", "NIL_specific"))%>%
  ggplot() +
  geom_segment(
    aes(
      x = as.integer(start) / 1000000,
      xend = as.integer(end) / 1000000,
      y = factor(NIL, levels = rev(unique(NIL))),
      yend = factor(NIL, levels = rev(unique(NIL))),
      color = region), linewidth = 3)+
  scale_color_manual(name="Haplotype", values = c("#0070c0ff" ,"#ff0000ff"),labels=c("B73", "Mo17"))+
  facet_grid(rows=vars(chromosome), scales="free_x")+
  labs(x="Position (Mbp)", y="NIL")+
  theme_classic() +
  theme(axis.text.x = element_text(size = 11),
        legend.text=element_text(size=11),
        strip.text.x = element_text(size = 11), 
        legend.text.align = 0)
```

![](images/map_introgressions.png)

### Genes in introgression

Regions A/A: B73 Regions B/B: Mo17

``` r
regions_genes <- list()

for (i in 1:10) {
  read.csv(paste0("data/introgression_call/genes_introgression/regions_genes_chr_", i, ".csv"))-> regions_genes[[i]]
}

names(regions_genes) <- paste0("chr", 1:10)


b015_regions_genes <- lapply(regions_genes, \(df) {
  df |> filter(region == "B/B", NIL=="b015")|> pull(gene)
})

b131_regions_genes <- lapply(regions_genes, \(df) {
  df |> filter(region == "B/B", NIL=="b131")|> pull(gene)
})

b172_regions_genes <- lapply(regions_genes, \(df) {
  df |> filter(region == "B/B", NIL=="b172")|> pull(gene)
})

m047_regions_genes <- lapply(regions_genes, \(df) {
  df |> filter(region == "A/A", NIL=="m047") |> pull(gene)
})

list_introgressed_genes <- list(b015_regions_genes, b131_regions_genes, b172_regions_genes, m047_regions_genes)

names(list_introgressed_genes) <- c("b015","b131","b172","m047")

# Collapse each list to merge genes from all chromosome
list_introgressed_genes_all <- lapply(list_introgressed_genes_all, unlist)
list_introgressed_genes_all <- lapply(list_introgressed_genes_all, as.vector)
names(list_introgressed_genes_all) <- c("b015","b131","b172","m047")

saveRDS(list_introgressed_genes_all, "data/introgression_call/list_introgressed_genes.Rds")

# % of genes introgressed (total = 39091)
lapply(list_introgressed_genes_all, function(x) (length(x)/39091)*100)

length(unique(unlist(list_introgressed_genes_all)))
# 7376
```

    $b015
    [1] 5.89394

    $b131
    [1] 6.321148

    $b172
    [1] 6.026963

    $m047
    [1] 6.01673

5 to 6% of genes introgressed so it actually follows the expected level
of introgression for the NILs (BC3S4) (around 6.3% of introgressed
material expected). We have a total of 7376 genes introgressed across
the four NILs

#### Overlap introgressed genes all

``` r
list_introgressed_genes_all <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

venn_obj <- venn.diagram(
  x = list_introgressed_genes_all,
  filename = NULL,
  fill = c("#a6cee3", "#1f78b4", "#b2df8a", "#33a02c"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 1.1, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

![](images/overlap_introgressed_genes.png)

Check on which chromosomes are the 197 overlapping in all 4 NILs

``` r
gene_info <- read.delim("data/annotations/gene.clean.bed", header=FALSE)
names(gene_info) <- c("chr","start","end","geneID")


# Merge information
gene_list_coords <- lapply(list_introgressed_genes_all, function(x) {
    gene_info[match(x, gene_info$geneID), ]
})

# Add genotype
gene_list_coords$m047$genotype="m047"
gene_list_coords$b015$genotype="b015"
gene_list_coords$b131$genotype="b131"
gene_list_coords$b172$genotype="b172"

# Gather all lists into one dataframe
df_gene_list_coords <- do.call(rbind, gene_list_coords)

df_gene_list_coords <- df_gene_list_coords %>%
    dplyr::relocate(geneID, .before = 1)

rownames(df_gene_list_coords) <- NULL

write.table(df_gene_list_coords,
            "data/introgression_call/list_introgressed_genes.txt", 
            row.names = F, quote = F)

length(unique(df_gene_list_coords$geneID))

# Get geneID and chromosome position for the overlapping genes
overlap_all <- Reduce(intersect, list_introgressed_genes_all)

gene_info_overlap <- gene_info %>% filter(geneID %in%  overlap_all)

table(gene_info_overlap$chr)
```

    chr6 
     197 

All 197 genes on chromosome 6. Put full list of introgressed genes in
Table S3.

#### Overlapping introgressed genes per chromosome

``` r
# Go over each chromosomes and gather the geneID for each NIL
v_chr <- paste0("chr",1:10)

list_introgression_per_chromosome <- list()

for (i in 1:length(v_chr)){

  df_name <- paste0("df_", v_chr[[i]])  
  
  value <- lapply(gene_list_coords, \(df) {
    df |> filter(chr == v_chr[[i]]) |> dplyr::select(geneID)
  })
  
  assign(df_name, value) 
  list_introgression_per_chromosome[[i]] <- get(df_name)
}

names(list_introgression_per_chromosome) <- paste0("chr",1:10)

list_vectors <- lapply(list_introgression_per_chromosome, \(df) df[[1]])

# Remove the sub variable geneID to get directly the geneID as vector
list_introgression_per_chromosome <- lapply(
  list_introgression_per_chromosome,
  \(chr) lapply(chr, \(df) df$geneID)
)
```

``` r
# Create a plot for each chromosome

for (i in 1:length(v_chr)){
  
  venn_obj <- venn.diagram(
    x = list_introgression_per_chromosome[[i]],
    filename = NULL,
    fill = c("#a6cee3", "#1f78b4", "#b2df8a", "#33a02c"),
    alpha = 0.5, lty = "blank",
    cex = 0.9,
    cat.cex = 1.1, cat.fontface = "bold",
    main=paste0("chr",i)
  )
  
  grid.newpage()
  grid.draw(venn_obj)
}
```

![](images/figure_intersect_introgressed_genes_per_chromosome.png)

1.  

## Allele-specific expression A/T 25S

Quantify the expression of the 35S transcriptional units being expressed
in the different samples using the A/T polymorphism present in B73
(CTTGAAAATCCGGAGGACCGAAT\[A/T\]) on subunit 25S and described in [Juppe
and Zimmer, 1993](https://doi.org/10.1007/BF00027113).

![](images/AT_polymorphism_scheme.png)

![](images/B73_AT_polymorphism_28S.png)

This same polymorphism was reused to identify B73/Mo17 allele-specific
expression bias of 45S rDNA with a kmer approach in [Liu et al.,
2017](https://www.nature.com/articles/srep42444).

We expect only T allele in B73, only A allele in Mo17, and 50/50 in
crosses if we have a additive expression levels of the B73 and Mo17 NORs
in the heterozygous plants.

### Data trimming

``` bash
mkdir /mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/trimmed_fastq
```

``` bash
#!/bin/bash
#
#SBATCH --job-name=trimming_cutadapt
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16000
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=04:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load apptainer/1.3.4

app_shortcut="apptainer run --bind /mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/ /sw/container/bioinformatics/cutadapt-5.0.sif"

input_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p sample_id.txt)

$app_shortcut cutadapt \
  -j 8 \
  -a AGATCGGAAGAGCACACGTCTGAACTCCAGTCA \
  -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT \
  -q 20,20 \
  --minimum-length 20 \
  -o trimmed_fastq/${input_file}_1.trimmed.fq.gz \
  -p trimmed_fastq/${input_file}_2.trimmed.fq.gz \
  raw_data/${input_file}/${input_file}_L1_1.fq.gz \
  raw_data/${input_file}/${input_file}_L1_2.fq.gz
```

### Mapping to active 35S transcriptional unit

``` bash
# Get genome
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0.fa.gz
gunzip Zm-B73-REFERENCE-NAM-5.0.fa.gz

echo -e "chr6\t16802261\t16808035\t35SS\t.\t-" > seq_35S_B73_T_allele.bed

bedtools getfasta -s -fi /mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/Zm-B73-REFERENCE-NAM-5.0.fa -bed seq_35S_B73_T_allele.bed > seq_35S_B73_T_allele.fa

# Rename sequence rDNA_35S_allele_T
sed -i '1 s/.*/>rDNA_35S_allele_T/' seq_35S_B73_T_allele.fa

bowtie-build -f seq_35S_B73_T_allele.fa seq_35S_B73_T_allele
```

``` bash

#!/bin/bash
#
#SBATCH --job-name=bowtie_mapping
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=16000
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=01:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load gcc bowtie samtools

input_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p sample_id.txt)

path_fastq="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/trimmed_fastq"

outdir="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_35S_T_allele"

bowtie -p 8 -S -x seq_35S_B73_T_allele \
-1 ${path_fastq}/${input_file}_1.trimmed.fq.gz -2 ${path_fastq}/${input_file}_2.trimmed.fq.gz | \
samtools view -F 4 -b |  samtools sort -o ${outdir}/mapped_reads/${input_file}.bam - 

samtools index ${outdir}/mapped_reads/${input_file}.bam
```

Visualize bam files on IGV at position 4223. The A/T polymorphism is
clearly visible and seems to follow an addtive expression pattern with
50/50 in NOR heterozygous plants, 100% T in B73 and 100% A in Mo17.

![](images/AT_polymorphism_IGV_RNAseq.png)

Gather read counts for each sample.

``` bash

cd mapped_reads

for i in *bam; do 
  nb_reads=$(samtools flagstats $i | grep "in total" | cut -d' ' -f1)
  echo -e "$i\t$nb_reads"
done | sort -k2n

b131xB73_3.bam  32864
b131_2.bam      41860
B73_2.bam       42372
B73xMo17_1.bam  43116
b131_3.bam      44208
m047_2.bam      45416
B73xb015_3.bam  47992
Mo17_1.bam      48312
B73xb015_2.bam  54102
b172_1.bam      56296
b172_2.bam      57604
b172xB73_3.bam  58176
B73xMo17_2.bam  63764
b131xB73_1.bam  64780
b015_3.bam      66152
b172xB73_2.bam  67022
Mo17_3.bam      67716
b131xB73_2.bam  70768
B73_1.bam       72610
b172xB73_1.bam  74252
B73xb015_1.bam  74718
m047_1.bam      75960
B73xb172_3.bam  81438
m047xMo17_3.bam 89518
B73xMo17_3.bam  103374
b131_1.bam      117132
b015_2.bam      121942
b172_3.bam      124260
m047xMo17_1.bam 132896
B73xb172_2.bam  135610
b015_1.bam      147148
m047_3.bam      151402
B73_3.bam       236124
Mo17_2.bam      260648
m047xMo17_2.bam 313012
B73xb172_1.bam  319056
```

### A/T calling

``` bash

#!/bin/bash
#
#SBATCH --job-name=bowtie_mapping
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=01:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load bcftools

for i in mapped_reads/*bam; do
  call=$(bcftools mpileup \
      -d 0 \
      -f seq_35S_B73_T_allele.fa \
      -r rDNA_35S_allele_T:4223-4223 \
      -a FORMAT/DP,FORMAT/AD \
      $i \
      -Ou |
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%DP\t%AD]\n')
  name=$(basename "$i" | cut -d. -f1)
  echo -e "$name\t$call" >> call_pos_4223.txt
done
```

    B73_1   rDNA_35S_allele_T       4223    T       A,G,<*> 1591    1584,6,1,0
    B73_2   rDNA_35S_allele_T       4223    T       A,C,<*> 747     737,8,2,0
    B73_3   rDNA_35S_allele_T       4223    T       A,C,G   5364    5331,28,3,2
    B73xMo17_1      rDNA_35S_allele_T       4223    T       A,C,<*> 822     416,405,1,0
    B73xMo17_2      rDNA_35S_allele_T       4223    T       A,C,<*> 1166    689,476,1,0
    B73xMo17_3      rDNA_35S_allele_T       4223    T       A,C,<*> 2183    1204,977,2,0
    B73xb015_1      rDNA_35S_allele_T       4223    T       A,C,<*> 1482    752,729,1,0
    B73xb015_2      rDNA_35S_allele_T       4223    T       A,C,<*> 1089    556,532,1,0
    B73xb015_3      rDNA_35S_allele_T       4223    T       A,C,<*> 956     531,423,2,0
    B73xb172_1      rDNA_35S_allele_T       4223    T       A,C,G   7615    3895,3710,7,3
    B73xb172_2      rDNA_35S_allele_T       4223    T       A,C,G   2734    1394,1333,5,2
    B73xb172_3      rDNA_35S_allele_T       4223    T       A,G,C   1609    781,825,2,1
    Mo17_1  rDNA_35S_allele_T       4223    T       A,C,<*> 1023    2,1020,1,0
    Mo17_2  rDNA_35S_allele_T       4223    T       A,G,C   5944    10,5926,5,3
    Mo17_3  rDNA_35S_allele_T       4223    T       A,<*>   1207    33,1174,0
    b015_1  rDNA_35S_allele_T       4223    T       A,C,G   2708    4,2698,5,1
    b015_2  rDNA_35S_allele_T       4223    T       A,C,G   2122    9,2110,2,1
    b015_3  rDNA_35S_allele_T       4223    T       A,G,<*> 1098    9,1088,1,0
    b131_1  rDNA_35S_allele_T       4223    T       A,C,<*> 2609    9,2593,7,0
    b131_2  rDNA_35S_allele_T       4223    T       A,<*>   767     22,745,0
    b131_3  rDNA_35S_allele_T       4223    T       A,C,G   777     17,758,1,1
    b131xB73_1      rDNA_35S_allele_T       4223    T       A,G,C   1447    726,716,3,2
    b131xB73_2      rDNA_35S_allele_T       4223    T       A,G,C   1816    924,890,1,1
    b131xB73_3      rDNA_35S_allele_T       4223    T       A,G,<*> 566     270,295,1,0
    b172_1  rDNA_35S_allele_T       4223    T       A,G,<*> 1007    1,1005,1,0
    b172_2  rDNA_35S_allele_T       4223    T       A,G,<*> 1077    11,1065,1,0
    b172_3  rDNA_35S_allele_T       4223    T       A,C,G   2074    19,2052,2,1
    b172xB73_1      rDNA_35S_allele_T       4223    T       A,<*>   1616    843,773,0
    b172xB73_2      rDNA_35S_allele_T       4223    T       A,C,G   1484    798,679,5,2
    b172xB73_3      rDNA_35S_allele_T       4223    T       A,C,<*> 1020    561,458,1,0
    m047_1  rDNA_35S_allele_T       4223    T       A,G,C   1540    1535,3,1,1
    m047_2  rDNA_35S_allele_T       4223    T       A,C,<*> 838     831,6,1,0
    m047_3  rDNA_35S_allele_T       4223    T       A,C,G   3380    3290,76,7,7
    m047xMo17_1     rDNA_35S_allele_T       4223    T       A,G,<*> 2692    1360,1331,1,0
    m047xMo17_2     rDNA_35S_allele_T       4223    T       A,C,G   7445    3841,3577,20,7
    m047xMo17_3     rDNA_35S_allele_T       4223    T       A,C,G   1784    908,866,9,1

| sample      | DP   | T    | A    | fraction_T | fraction_A |
|-------------|------|------|------|------------|------------|
| B73_1       | 1591 | 1584 | 6    | 100%       | 0%         |
| B73_2       | 747  | 737  | 8    | 99%        | 1%         |
| B73_3       | 5364 | 5331 | 28   | 99%        | 1%         |
| B73xMo17_1  | 822  | 416  | 405  | 51%        | 49%        |
| B73xMo17_2  | 1166 | 689  | 476  | 59%        | 41%        |
| B73xMo17_3  | 2183 | 1204 | 977  | 55%        | 45%        |
| B73xb015_1  | 1482 | 752  | 729  | 51%        | 49%        |
| B73xb015_2  | 1089 | 556  | 532  | 51%        | 49%        |
| B73xb015_3  | 956  | 531  | 423  | 56%        | 44%        |
| B73xb172_1  | 7615 | 3895 | 3710 | 51%        | 49%        |
| B73xb172_2  | 2734 | 1394 | 1333 | 51%        | 49%        |
| B73xb172_3  | 1609 | 781  | 825  | 49%        | 51%        |
| Mo17_1      | 1023 | 2    | 1020 | 0%         | 100%       |
| Mo17_2      | 5944 | 10   | 5926 | 0%         | 100%       |
| Mo17_3      | 1207 | 33   | 1174 | 3%         | 97%        |
| b015_1      | 2708 | 4    | 2698 | 0%         | 100%       |
| b015_2      | 2122 | 9    | 2110 | 0%         | 100%       |
| b015_3      | 1098 | 9    | 1088 | 1%         | 99%        |
| b131_1      | 2609 | 9    | 2593 | 0%         | 100%       |
| b131_2      | 767  | 22   | 745  | 3%         | 97%        |
| b131_3      | 777  | 17   | 758  | 2%         | 98%        |
| b131xB73_1  | 1447 | 726  | 716  | 50%        | 50%        |
| b131xB73_2  | 1816 | 924  | 890  | 51%        | 49%        |
| b131xB73_3  | 566  | 270  | 295  | 48%        | 52%        |
| b172_1      | 1007 | 1    | 1005 | 0%         | 100%       |
| b172_2      | 1077 | 11   | 1065 | 1%         | 99%        |
| b172_3      | 2074 | 19   | 2052 | 1%         | 99%        |
| b172xB73_1  | 1616 | 843  | 773  | 52%        | 48%        |
| b172xB73_2  | 1484 | 798  | 679  | 54%        | 46%        |
| b172xB73_3  | 1020 | 561  | 458  | 55%        | 45%        |
| m047_1      | 1540 | 1535 | 3    | 100%       | 0%         |
| m047_2      | 838  | 831  | 6    | 99%        | 1%         |
| m047_3      | 3380 | 3290 | 76   | 98%        | 2%         |
| m047xMo17_1 | 2692 | 1360 | 1331 | 51%        | 49%        |
| m047xMo17_2 | 7445 | 3841 | 3577 | 52%        | 48%        |
| m047xMo17_3 | 1784 | 908  | 866  | 51%        | 49%        |

### Strand mapping bias

Our libraries (NEBNext Ultra II Directional RNA Library Prep Kit (NEB
\#E7760)) are in RF configuration. In RNA-seq data analysis, RF
strandness (also known as first-strand or fr-firststrand) means the
first sequencing read (R1) aligns to the reverse/anti-sense strand of
the transcript, while the second read (R2) aligns to the forward/sense
strand.

``` bash
module load samtools

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_35S_T_allele/mapped_reads

# Check

# First in pair
samtools view -f 64 m047_2.bam | wc -l
22708

# Second in pair
samtools view -f 128 m047_2.bam | wc -l
22708

# Reads in proper paid (22708x2)
samtools view -f 3 m047_2.bam | wc -l
45416

# All R1 mapping reverse strand (so transcription sense for RF library)
for i in *bam; do 
  samtools view -c -f 80 $i >> count_forward.txt
done

# All R1 mapping forward strand (so antisense for RF library)
for i in *bam; do 
  samtools view -c -f 64 -F 16 $i >> count_reverse.txt
done
```

| sample      | reads_mapped_35S | sense   | antisense | percent_sense |
|-------------|------------------|---------|-----------|---------------|
| B73_1       | 36,305           | 36,268  | 37        | 99.90%        |
| B73_2       | 21,186           | 21,163  | 23        | 99.89%        |
| B73_3       | 118,062          | 117,941 | 121       | 99.90%        |
| B73xMo17_1  | 21,558           | 21,544  | 14        | 99.94%        |
| B73xMo17_2  | 31,882           | 31,845  | 37        | 99.88%        |
| B73xMo17_3  | 51,687           | 51,594  | 93        | 99.82%        |
| B73xb015_1  | 37,359           | 37,329  | 30        | 99.92%        |
| B73xb015_2  | 27,051           | 27,011  | 40        | 99.85%        |
| B73xb015_3  | 23,996           | 23,972  | 24        | 99.90%        |
| B73xb172_1  | 159,528          | 159,371 | 157       | 99.90%        |
| B73xb172_2  | 67,805           | 67,736  | 69        | 99.90%        |
| B73xb172_3  | 40,719           | 40,681  | 38        | 99.91%        |
| Mo17_1      | 24,156           | 24,130  | 26        | 99.89%        |
| Mo17_2      | 130,324          | 130,210 | 114       | 99.91%        |
| Mo17_3      | 33,858           | 33,824  | 34        | 99.90%        |
| b015_1      | 73,574           | 73,470  | 104       | 99.86%        |
| b015_2      | 60,971           | 60,897  | 74        | 99.88%        |
| b015_3      | 33,076           | 33,032  | 44        | 99.87%        |
| b131_1      | 58,566           | 58,506  | 60        | 99.90%        |
| b131_2      | 20,930           | 20,899  | 31        | 99.85%        |
| b131_3      | 22,104           | 22,082  | 22        | 99.90%        |
| b131xB73_1  | 32,390           | 32,353  | 37        | 99.89%        |
| b131xB73_2  | 35,384           | 35,359  | 25        | 99.93%        |
| b131xB73_3  | 16,432           | 16,409  | 23        | 99.86%        |
| b172_1      | 28,148           | 28,125  | 23        | 99.92%        |
| b172_2      | 28,802           | 28,766  | 36        | 99.88%        |
| b172_3      | 62,130           | 62,060  | 70        | 99.89%        |
| b172xB73_1  | 37,126           | 37,094  | 32        | 99.91%        |
| b172xB73_2  | 33,511           | 33,467  | 44        | 99.87%        |
| b172xB73_3  | 29,088           | 29,061  | 27        | 99.91%        |
| m047_1      | 37,980           | 37,945  | 35        | 99.91%        |
| m047_2      | 22,708           | 22,676  | 32        | 99.86%        |
| m047_3      | 75,701           | 75,633  | 68        | 99.91%        |
| m047xMo17_1 | 66,448           | 66,383  | 65        | 99.90%        |
| m047xMo17_2 | 156,506          | 156,346 | 160       | 99.90%        |
| m047xMo17_3 | 44,759           | 44,710  | 49        | 99.89%        |

\>99.8% of the reads map to the sense strand.

### Mapping bowtie 3 mismatches RNA-seq

Map R1 with 3 mismatches allowed

``` bash


#!/bin/bash
#
#SBATCH --job-name=bowtie_mapping
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=16000
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=01:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load gcc bowtie samtools

input_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p sample_id.txt)

path_fastq="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/trimmed_fastq"

outdir="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_35S_T_allele"

bowtie -p 8 -v 3 -S -x seq_35S_B73_T_allele \
-q ${path_fastq}/${input_file}_1.trimmed.fq.gz  | \
samtools view -F 4 -b |  samtools sort -o ${outdir}/mapped_reads_v3/${input_file}.bam - 

samtools index ${outdir}/mapped_reads_v3/${input_file}.bam
```

1.  

## Gene expression analysis

### Creating Salmon indexes

``` bash

cd /mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/mapping_index_salmon

# Get fasta file of the genome assemblies
server="http://ftp.ensemblgenomes.org/pub/plants/release-51"

wget ${server}/fasta/zea_mays/dna/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa.gz

gunzip Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa.gz

samtools index Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa

# Create decoys.txt
cut -f1 Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa.fai > decoys.txt

# Get cDNA sequences
wget ${server}//fasta/zea_mays/cdna/Zea_mays.Zm-B73-REFERENCE-NAM-5.0.cdna.all.fa.gz

gunzip Zea_mays.Zm-B73-REFERENCE-NAM-5.0.cdna.all.fa.gz

# Merge all fasta files and remove extra information from the headers
cat Zea_mays.Zm-B73-REFERENCE-NAM-5.0.cdna.all.fa Zea_mays.Zm-B73-REFERENCE-NAM-5.0.dna.toplevel.fa | cut -d' ' -f1 > B73_NAM5_index.fasta
```

``` bash
#!/bin/bash
#SBATCH --job-name=build_index_salmon
#SBATCH --partition=medium
#SBATCH --mem=60G
#SBATCH --time=05:00:00
#SBATCH --cpus-per-task=8
#SBATCH --output=slurm/%x.%j.out
#SBATCH --error=slurm/%x.%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load salmon/1.10.2

salmon index -t B73_NAM5_index.fasta -p 8 -i B73_NAM5_index --decoys decoys.txt
```

It took 30 minutes with 60 Gb RAM and 8 threads.

Create a tx2gene file (transcript id in 1st column and gene id in second
column, header names are not important).

``` bash

samtools faidx Zea_mays.Zm-B73-REFERENCE-NAM-5.0.cdna.all.fa

cut -f1 Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa.fai | cut -d_ -f1 > gene
cut -f1 Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa.fai > tx

paste tx gene > tx2gene.txt
rm tx gene
```

### Mapping with Salmon

``` bash
# Old location
cd /usr/users/npghpc/data/NGS_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100

# New location
cd /mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100
```

``` bash
#!/bin/bash
#SBATCH --job-name=salmon_mapping
#SBATCH --cpus-per-task=12
#SBATCH --partition=medium
#SBATCH --mem=30G
#SBATCH --time=00:40:00
#SBATCH -o slurm/%x.%a.%j.out
#SBATCH -e slurm/%x.%a.%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load gcc/14.2.0 openmpi/4.1.7 salmon/1.10.3

sample_id=$(sed -n ${SLURM_ARRAY_TASK_ID}p sample_id.txt)
fastq1="raw_data/${sample_id}/${sample_id}_L1_1.fq.gz"
fastq2="raw_data/${sample_id}/${sample_id}_L1_2.fq.gz"

path_index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/mapping_index_salmon/B73_NAM5_index"
output_dir="/usr/users/npghpc/data/NGS_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/salmon_mapping"

salmon quant -p 12 --libType A -i $path_index -1 $fastq1 -2 $fastq2 \
  -o ${output_dir}/$sample_id --validateMappings --gcBias
```

The mapping took around 4-5 min.

Library type as automatically defined as ISR by Salmon

``` bash
find salmon_mapping -name "*log" -exec grep "likely library" {} \;
```

### Mapping rate

``` bash

find salmon_mapping -name "salmon_quant.log" -exec echo {} \; -exec grep "Mapping rate" {} \;   > mapping_rate.txt
```

The mapping rate is from 37.55% (B73xb172_3) to 88% (b172_3) (35/36
samples \> 82%)

The sample with low mapping rate is B73xb172_3. Perhaps there is
contamination in this sample?

### Fungal contamination in B73xb172_3

``` bash
# Convert fastq to fasta (fastq not used as input in NCBI FCS GX
seqkit fq2fa B73xb172_3_L1_1.fq.gz > B73xb172_3_L1_1.fa

# Keep only the first part of read names (e.g. V350165569L4C001R00100002554:0:0:0:0
# instead of V350165569L4C001R00100002554:0:0:0:0 1:N:0:AGGATAGG_GGAATCTC)
cut -d' ' -f1 B73xb172_3_L1_1.fa > B73xb172_3_L1_1.simplified_readname.fa

seqkit stats B73xb172_3_L1_1.simplified_readname.fa
file                                    format  type   num_seqs      sum_len  min_len  avg_len  max_len
B73xb172_3_L1_1.simplified_readname.fa  FASTA   DNA   8,966,663  896,666,300      100      100      100
```

Upload one fasta file B73xb172_3_L1_1.simplified_readname.fa from the R1
pair on usegalaxy.org and run NCBI FCS GX (use taxonomic identifier
4577, Zea mays).

Export Action report as `NCBI_FCS_GX_B73xb172_3.tabular`

``` bash

# Out of the 8,966,663 sequence used as input, half (4063991) are tagged as contaminants

wc -l NCBI_FCS_GX_B73xb172_3.tabular
4063991 NCBI_FCS_GX_B73xb172_3.tabular

cut -f6 NCBI_FCS_GX_B73xb172_3.tabular | sort | uniq -c
     25 anml:amphibians
     33 anml:birds
    247 anml:crustaceans
     31 anml:echinoderms
   2415 anml:insects
    393 anml:mammals
      3 anml:marsupials
    146 anml:molluscs
   5822 anml:primates
     87 anml:reptiles
     20 anml:rodents
     43 arch:archaea
      1 div
 140204 fung:ascomycetes
3790995 fung:basidiomycetes
  41041 fung:budding yeasts
   9771 fung:chytrids
  66300 fung:fungi
    815 prok:CFB group bacteria
    297 prok:a-proteobacteria
    231 prok:b-proteobacteria
     38 prok:bacteria
    132 prok:cyanobacteria
      8 prok:d-proteobacteria
    992 prok:firmicutes
    358 prok:g-proteobacteria
      1 prok:green sulfur bacteria
   3391 prok:high GC Gram+
      6 prok:proteobacteria
     48 prst:euglenoids
      1 synt:synthetic
     24 virs:eukaryotic viruses
     66 virs:prokaryotic viruses
      5 virs:viruses
```

Biggest contamination mapped as fung:basidiomycetes.

``` bash

cat NCBI_FCS_GX_B73xb172_3.tabular | cut -f8  | sort | uniq -c | sort -r
584719 Psilocybe cubensis
 270751 Galerina marginata
 242401 Pleurotus citrinopileatus
 176408 Psilocybe cf. subviscida
 172890 Tricholomella constricta
 146609 Psilocybe azurescens
 141539 Lyophyllum atratum
 119538 Psilocybe mexicana
 108978 Pholiota molesta
  96796 Agrocybe pediades
  74672 Lepiota venenata
  68680 Neoantrodia serialis
  61894 Hericium coralloides
  60324 Pleurotus sapidus
  56757 Pholiota adiposa
  49694 Mucidula mucida
  41517 Calvatia gigantea
  41217 Panellus pusillus
  40181 Grifola frondosa
  38644 Gloeostereum incarnatum
  37041 Abortiporus biennis
  36085 Ceratobasidium sp. AG-Ba
  34120 Lactarius quietus
```

Filter out contaminant reads:

``` bash
# Retrieve only seq_id (first column)
grep -v "#" NCBI_FCS_GX_B73xb172_3.tabular| cut -f1 > NCBI_FCS_GX_B73xb172_3.seqID

# Exclude all reads matching the contaminant seq_id (same read ID for R1 and R2)
cd /mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/raw_data/B73xb172_3

cp /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/NCBI_FCS_GX_B73xb172_3.seqID .

srun -p scc-cpu seqkit grep -v -f NCBI_FCS_GX_B73xb172_3.seqID B73xb172_3_L1_1.fq.gz > B73xb172_3_L1_1.cleaned.fq &

srun -p scc-cpu seqkit grep -v -f NCBI_FCS_GX_B73xb172_3.seqID B73xb172_3_L1_2.fq.gz > B73xb172_3_L1_2.cleaned.fq &

# Before cleaning
seqkit stats *.fq.gz
processed files:  2 / 2 [======================================] ETA: 0s. done
file                   format  type   num_seqs      sum_len  min_len  avg_len  max_len
B73xb172_3_L1_1.fq.gz  FASTQ   DNA   8,966,663  896,666,300      100      100      100
B73xb172_3_L1_2.fq.gz  FASTQ   DNA   8,966,663  896,666,300      100      100      100

# After cleaning
seqkit stats *fq
processed files:  2 / 2 [======================================] ETA: 0s. done
file                        format  type   num_seqs      sum_len  min_len  avg_len  max_len
B73xb172_3_L1_1.cleaned.fq  FASTQ   DNA   4,902,674  490,267,400      100      100      100
B73xb172_3_L1_2.cleaned.fq  FASTQ   DNA   4,902,674  490,267,400      100      100      100

# Create new dir to put the contaminated fastq files
mkdir contaminated_fastq_raw
mv B73xb172_3_L1_1.fq.gz B73xb172_3_L1_2.fq.gz contaminated_fastq_raw

# Rename cleaned up
mv B73xb172_3_L1_1.cleaned.fq B73xb172_3_L1_1.fq
mv B73xb172_3_L1_2.cleaned.fq B73xb172_3_L1_2.fq

# Compress files
gzip B73xb172_3_L1_1.fq
gzip B73xb172_3_L1_2.fq
```

NB: Upload filtered data on NCBI!

Redo mapping with cleaned fastq files

``` bash
#!/bin/bash
#SBATCH --job-name=salmon_mapping
#SBATCH --cpus-per-task=12
#SBATCH --partition=scc-cpu
#SBATCH --mem=20G
#SBATCH --time=00:40:00
#SBATCH -o slurm/%x.%a.%j.out
#SBATCH -e slurm/%x.%a.%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load gcc/14.2.0 openmpi/4.1.7 salmon/1.10.3

fastq1="raw_data/B73xb172_3/B73xb172_3_L1_1.fq.gz"
fastq2="raw_data/B73xb172_3/B73xb172_3_L1_2.fq.gz"

path_index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/mapping_index_salmon/B73_NAM5_index"
output_dir="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/salmon_mapping"

salmon quant -p 12 --libType A -i $path_index -1 $fastq1 -2 $fastq2 \
  -o ${output_dir}/B73xb172_3 --validateMappings --gcBias
```

``` bash
# Mapping with contaminated reads
grep "Mapping rate" salmon_mapping.12.9282912.err
[2025-06-20 09:54:23.038] [jointLog] [info] Mapping rate = 37.5552%

# Mapping with filtered reads
grep "Mapping rate" salmon_mapping.4294967294.15772631.err
[2026-09-07 10:38:52.411] [jointLog] [info] Mapping rate = 68.6577%
```

The mapping rate moved from 37.55% to 68.65% but is still lower than the
80% of other samples.

### Import read count in R

DESeq2 (v1.46.0)

Copy quant files in project folder

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

# Import tx2gene file
tx2gene <- read.table("data/rnaseq/tx2gene.txt", quote="\"", comment.char="")

# Path to quant.sf files
files <- file.path("data/rnaseq/salmon_mapping", coldata$sample, "quant.sf")
names(files) <- coldata$sample
all(file.exists(files))

# Import salmon data
txi <- tximport(files, type="salmon", tx2gene=tx2gene)

# Check if sample names match in txi and coldata
colnames(txi$abundance)== coldata$sample

saveRDS(txi, "data/rnaseq/txi.rds")

#txi_df <- as.data.frame(txi)
```

### PCA gene expression

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

txi <- readRDS("data/rnaseq/txi.rds")

# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "genotype"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

ggplot(pcaData, aes(PC1, PC2, color = genotype, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/PCA_salmon_RNAseq.png) Replicates cluster tightly together.
B73xb015 and b015 cluster separately, probably due to the fact they were
collected at a different time-point and dates (9 DAS for b015 and 11 DAS
for B73xb015) while all others were collected at 12 DAS.

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/PCA_salmon_NOR.png)

### PCA gene expression without introgressed genes

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

# Import tx2gene file
tx2gene <- read.table("data/rnaseq/tx2gene.txt", quote="\"", comment.char="")

# Path to quant.sf files
files <- file.path("data/rnaseq/salmon_mapping", coldata$sample, "quant.sf")
names(files) <- coldata$sample
all(file.exists(files))

# Import salmon data
txi <- tximport(files, type="salmon", tx2gene=tx2gene)

# Check if sample names match in txi and coldata
colnames(txi$abundance)== coldata$sample

saveRDS(txi, "data/rnaseq/txi_all.rds")


# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)


list_genes_introgressions <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

list_genes_introgressions_merged <- unique(unlist(list_genes_introgressions))
# 7376 genes

#dds <- dds[!rownames(dds) %in% list_genes_introgressions_merged, ]

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/PCA_without_introgressed_genes.png)

### Expression genes RegionA

The 56 genes annotated in B73 RegionA should be absent in Mo17 and
B73-NILs b015, b131, and b172. We expect no expression in these samples.

``` r
txi <- readRDS("data/rnaseq/txi.rds")

# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

list_genes_regionA <- readRDS("data/annotations/list_genes_regionA.Rds")

txi_subset <- lapply(txi, function(x) {
  if (is.matrix(x)) x[rownames(x) %in% list_genes_regionA, ] else x
})

# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi_subset,
                  colData = coldata,
                  design = ~ NOR)

# Likelihood ratio test
dds <- DESeq(dds)

# Variance stabilizing transformation
vsd <- varianceStabilizingTransformation(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))


col <- c("#1b9e77","#d95f02")

ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/PCA_RegionA_gene_expression.png)

It is clear that all genotypes that contain at least one copy of the B73
NOR cluster apart from the B73-NILs and Mo17.

``` r
dds <- DESeq(dds)

mat <- counts(dds, normalized=T)

# How many genes are not expressed at all
sum(rowSums(mat)==0)
# 12

# Keep only genes with som expression (otherwise, scaling will results in NaN)
mat_cleaned <- mat[rowSums(mat) != 0,]

# Transpose and z-scaled
mat.z <- t(apply(mat_cleaned, 1, scale))
colnames(mat.z) <- coldata$sample

Heatmap(mat.z, cluster_rows = T, cluster_columns = T, 
        column_labels = colnames(mat.z), name = "Z-score")
```

![](images/heatmap_genes_RegionA.png)

``` r
plot_gene("Zm00001eb262740")

plot_gene("Zm00001eb262920")

plot_gene("Zm00001eb262730")

plot_gene("Zm00001eb262720")

plot_gene("Zm00001eb262530")
```

``` r
cts_norm <- counts(dds)

csums_cts <- colSums(cts_norm)
```

### Expression NOR genes

180 genes identified in B73 NOR.

``` r
txi <- readRDS("data/rnaseq/txi.rds")

# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)



list_genes_NOR <- readRDS("data/annotations/list_genes_NOR.Rds")

txi_subset <- lapply(txi, function(x) {
  if (is.matrix(x)) x[rownames(x) %in% list_genes_NOR, ] else x
})


# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi_subset,
                  colData = coldata,
                  design = ~ genotype)


# Likelihood ratio test
dds <- DESeq(dds)

# Get results
#res <- results(res)

# Variance stabilizing transformation
vsd <- varianceStabilizingTransformation(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "genotype"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

ggplot(pcaData, aes(PC1, PC2, color = genotype, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/PCA_NOR_genes.png)

``` r
plot_gene <- function(geneID) {
  data <- plotCounts(dds,
    gene = geneID, intgroup = "genotype",
    main = geneID, return = TRUE
  )

  data$genotype <- factor(data$genotype, levels = c("B73", "Mo17", "b015", "b131", "b172", "m047", "B73xMo17", "B73xb015", "b131xB73", "B73xb172", "b172xB73", "m047xMo17"), ordered = T)

  data %>%
    ggplot(aes(x = genotype, y = count)) +
    geom_boxplot(fill = "white", outlier.colour = NA) +
    geom_point(size = 2) +
    theme_bw() +
    ggtitle(geneID) +
    theme(plot.title = element_text(hjust = 0.5)) +
    ylab("Normalized read count") +
    xlab("Genotype") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1))
}

list_genes_regionA <- readRDS("data/annotations/list_genes_regionA.Rds")


plot_gene(list_genes_regionA[[34]])
```

### Expression NOR genes outside of RegionA

126 genes

``` r
txi <- readRDS("data/rnaseq/txi.rds")

# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)


list_genes_NOR_wo_RegionA <- readRDS("data/annotations/list_genes_NOR_wo_RegionA.Rds")

txi_subset <- lapply(txi, function(x) {
  if (is.matrix(x)) x[rownames(x) %in% list_genes_NOR_wo_RegionA, ] else x
})


# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi_subset,
                  colData = coldata,
                  design = ~ genotype)


# Likelihood ratio test
dds <- DESeq(dds)

# Get results
#res <- results(res)

# Variance stabilizing transformation
vsd <- varianceStabilizingTransformation(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "genotype"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

ggplot(pcaData, aes(PC1, PC2, color = genotype, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/PCA_NOR_genes_outside_RegionA.png)

``` r
require(ComplexHeatmap)

dds <- DESeq(dds)

mat <- counts(dds, normalized=T)

# How many genes are not expressed at all
sum(rowSums(mat)==0)
# 45

# Keep only genes with som expression (otherwise, scaling will results in NaN)
mat_cleaned <- mat[rowSums(mat) != 0,]

# Transpose and z-scaled
mat.z <- t(apply(mat_cleaned, 1, scale))
colnames(mat.z) <- coldata$sample

Heatmap(mat.z, cluster_rows = T, cluster_columns = T, 
        column_labels = colnames(mat.z), name = "Z-score")
```

![](images/heatmap_genes_NOR_outside_RegionA.png)

### Expression control genes

#### ZmR1 (Xu et al., 2026)

*ZmR1* (Zm00001eb429330), an anthocyanin r gene, was found to be
positively associated with heterosis and highly expressed in hybrids (Xu
el al 2026 10.1038/s41467-026-72804-y).

``` r
txi <- readRDS("data/rnaseq/txi.rds")

# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)

plot_gene("Zm00001eb429330")
```

![](images/expression_Zm00001eb429330_ZmR1.png)

#### 9 housekeeping genes Lin et al 2014

``` r
require(patchwork)

# geneID on Supp fig 3
v5_names_lin_2014 <- c("Zm00001eb377750","Zm00001eb350890","Zm00001eb350900","Zm00001eb237090","Zm00001eb297070","Zm00001eb191020","Zm00001eb076610","Zm00001eb159420","Zm00001eb105540","Zm00001eb270840")

list_plots <- list()

for (i in 1:length(v5_names_lin_2014)){
  list_plots[[i]] <- plot_gene(v5_names_lin_2014[[i]])
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 5)

ggsave(
  "images/nine_houskeeping_genes_plots.png",
  combined,
  width = 10,
  height = 18,
  dpi = 300
)
```

![](images/nine_houskeeping_genes_plots.png)

### b015 and B73xb015 outsider

Identify what genes make b015 and B73xb015 so far from B73 and B73-like
NIL samples.

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_b015.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

# Import tx2gene file
tx2gene <- read.table("data/rnaseq/tx2gene.txt", quote="\"", comment.char="")

# Path to quant.sf files
files <- file.path("data/rnaseq/salmon_mapping", coldata$sample, "quant.sf")
names(files) <- coldata$sample
all(file.exists(files))

# Import salmon data
txi <- tximport(files, type="salmon", tx2gene=tx2gene)

# Check if sample names match in txi and coldata
colnames(txi$abundance)== coldata$sample
```

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ group)

# Variance stabilizing transformation
vsd <- vst(dds, blind = F)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "group"), returnData=TRUE)



# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

p1 <- ggplot(pcaData, aes(PC1, PC2, color = group.1, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds)

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>% rownames_to_column("geneID") %>% filter(padj < 0.05)
```

``` r
lp <- perform_GO(sigDEG$geneID)

lp[[1]]
lp[[2]]
lp[[3]]
#lp[[4]]
```

### Expression ribosomal proteins

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq

gff_file="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.genes.gff3"

grep "ribosomal protein" $gff_file | cut -f9 | cut -d"=" -f2 | cut -d";" -f1 | sort | uniq > list_ribosomal_protein_genes.txt

unix2dos list_ribosomal_protein_genes.txt
# 416 genes
```

``` r
list_ribosomal_protein_genes  <- read.table("data/rnaseq/list_ribosomal_protein_genes.txt", quote="\"", comment.char="")


# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

txi <- readRDS("data/rnaseq/txi.rds")

# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)

txi_subset <- lapply(txi, function(x) {
  if (is.matrix(x)) x[rownames(x) %in% list_ribosomal_protein_genes$V1, ] else x
})

# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi_subset,
                  colData = coldata,
                  design = ~ genotype)


# Likelihood ratio test
dds <- DESeq(dds)


# Variance stabilizing transformation
vsd <- varianceStabilizingTransformation(dds)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "genotype"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

ggplot(pcaData, aes(PC1, PC2, color = genotype, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

``` r
# geneID on Supp fig 3
list_plots <- list()

for (i in 1:length(list_ribosomal_protein_genes$V1)){
  list_plots[[i]] <- plot_gene(list_ribosomal_protein_genes$V1[[i]])
}
```

1.  

## 35S expression levels

### Use an active copy (T allele) for mapping

Select a copy that seems to have canonical sizes for 18S, 5.8S, and 25S

``` bash

echo -e "chr6\t16802261\t16808035\t35SS\t.\t-" > seq_35S_B73_T_allele.bed

bedtools getfasta -s -fi /mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/Zm-B73-REFERENCE-NAM-5.0.fa -bed seq_35S_B73_T_allele.bed > seq_35S_B73_T_allele.fa
```

### Create index Salmon

Don’t add decoy to go faster to build salmon index.

``` bash
cd /mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5

# Change name fasta from chr6:16802261-16808035(-) to rDNA_35S_allele_T
cp seq_35S_B73_T_allele.fa seq_35S_B73_T_allele_renamed.fa

cat Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa seq_35S_B73_T_allele_renamed.fa | fold > mapping_index_salmon_35S/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna_plus_35S.fa
```

``` bash

#!/bin/bash
#SBATCH --job-name=build_index_salmon
#SBATCH --partition=scc-cpu
#SBATCH --mem=20G
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=8
#SBATCH --output=slurm/%x.%j.out
#SBATCH --error=slurm/%x.%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load gcc/14.2.0 openmpi/4.1.7 salmon/1.10.3

salmon index -t Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna_plus_35S.fa -p 8 -i B73_NAM5_index_35S
```

Create a tx2gene file (transcript id in 1st column and gene id in second
column, header names are not important).

``` bash
samtools faidx Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna_plus_35S.fa

cut -f1 Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna_plus_35S.fa.fai | cut -d_ -f1 > gene
cut -f1 Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna_plus_35S.fa.fai > tx

paste tx gene > tx2gene.txt
rm tx gene
```

### Mapping with Salmon

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_salmon_35S

cp /mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/sample_id.txt .
```

``` bash
#!/bin/bash
#SBATCH --job-name=salmon_mapping
#SBATCH --cpus-per-task=12
#SBATCH --partition=scc-cpu
#SBATCH --mem=30G
#SBATCH --time=00:40:00
#SBATCH -o slurm/%x.%a.%j.out
#SBATCH -e slurm/%x.%a.%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load gcc/14.2.0 openmpi/4.1.7 salmon/1.10.3

sample_id=$(sed -n ${SLURM_ARRAY_TASK_ID}p sample_id.txt)
fastq1="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/raw_data/${sample_id}/${sample_id}_L1_1.fq.gz"

fastq2="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_PE100/raw_data/${sample_id}/${sample_id}_L1_2.fq.gz"

path_index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/mapping_index_salmon_35S/B73_NAM5_index_35S"

output_dir="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_salmon_35S"

salmon quant -p 12 --libType A -i $path_index -1 $fastq1 -2 $fastq2 \
  -o ${output_dir}/$sample_id --validateMappings --gcBias
```

### Import data in DESeq2

DESeq2 (v1.46.0)

Copy quant file in project folder data/rnaseq/35S_mapping_salmon from
/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_salmon_35S

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

# Import tx2gene file
tx2gene <- read.table("data/rnaseq/35S_mapping_salmon/tx2gene.txt", quote="\"", comment.char="")

# Path to quant.sf files
files <- file.path("data/rnaseq/35S_mapping_salmon", coldata$sample, "quant.sf")
names(files) <- coldata$sample
all(file.exists(files))

# Import salmon data
txi <- tximport(files, type="salmon", tx2gene=tx2gene)

# Check if sample names match in txi and coldata
colnames(txi$abundance)== coldata$sample

dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)
```

``` r
geneID <- "rDNA"

data <- plotCounts(dds,
  gene = geneID, intgroup = "genotype",
  main = geneID, return = TRUE
)
  
data$genotype <- factor(data$genotype, 
                          levels = c("B73", "Mo17", "b015", "b131", 
                                     "b172", "m047", "B73xMo17", 
                                     "B73xb015", "b131xB73", "B73xb172", 
                                     "b172xB73", "m047xMo17"), ordered = T)

ggplot(data, aes(x = genotype, y = count)) +
  stat_summary(
    fun = mean,
    geom = "col",
    fill="#1f78b4",
    width = 0.7
  ) +
  stat_summary(
    fun.data = mean_sdl,
    fun.args = list(mult = 1),
    geom = "errorbar",
    width = 0.15
  ) +
  geom_jitter(
    width = 0.08,
    size = 2
  ) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5)) +
    ylab("Normalized read count") +
    xlab("Genotype") +
    theme(axis.text.x = element_text(angle = 40, hjust = 1)) +  theme(axis.text.x = element_text(color="black"), 
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
        theme(plot.title = element_text(hjust = 0.5)) + 
        scale_y_continuous(labels = scales::comma_format()) 
```

![](images/expression_35S_salmon_with_B73xb172_3.png)

B73xb172_3 is clearly an outlier when coming to 35S expression. We
clearly see a fungal contamination in B73xb172_3 library despite remove
the reads considered as contaminants, it is probably difficult to
distinguish maize from fungal rRNA sequences due to high sequence
conservation and the Salmon algorithm, which is a quasi-mapping (

``` r
data %>% filter(!grepl("B73xb172_3", rownames(data))) %>% ggplot(aes(x = genotype, y = count)) +
  stat_summary(
    fun = mean,
    geom = "col",
    fill="#1f78b4",
    width = 0.7
  ) +
  stat_summary(
    fun.data = mean_sdl,
    fun.args = list(mult = 1),
    geom = "errorbar",
    width = 0.15
  ) +
  geom_jitter(
    width = 0.08,
    size = 2
  ) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5)) +
    ylab("Normalized read count") +
    xlab("Genotype") +
    theme(axis.text.x = element_text(angle = 40, hjust = 1)) +  theme(axis.text.x = element_text(color="black"), 
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
        theme(plot.title = element_text(hjust = 0.5)) + 
        scale_y_continuous(labels = scales::comma_format()) 
```

![](images/expression_35S_salmon.png)

There is variation across replicates for Mo17, B73xb172, and m047xMo17.
No clear if heterozygous plants show higher or lower 35S expression.

### Statistics

Compare expression in each cross with mid-parent value

``` r
geneID <- "rDNA"

data <- plotCounts(dds,
  gene = geneID, intgroup = "genotype",
  main = geneID, return = TRUE
)
  
data$genotype <- factor(data$genotype, 
                          levels = c("B73", "Mo17", "b015", "b131", 
                                     "b172", "m047", "B73xMo17", 
                                     "B73xb015", "b131xB73", "B73xb172", 
                                     "b172xB73", "m047xMo17"), ordered = T)

# Discard B73xb172_3 from the analysis
data <- data %>% filter(!grepl("B73xb172_3", rownames(data))) 
```

#### B73xMo17

``` r
data_sub <- data %>% filter(genotype %in% c("B73","Mo17","B73xMo17"))
data_sub$sample <- rownames(data_sub)
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(count~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(count[NOR=="heterozygous"], count[NOR=="homozygous"], var.equal=FALSE))
```

        Bartlett test of homogeneity of variances

    data:  count by NOR
    Bartlett's K-squared = 5.6194, df = 1, p-value = 0.01776


        Welch Two Sample t-test

    data:  count[NOR == "heterozygous"] and count[NOR == "homozygous"]
    t = -1.0169, df = 5.2196, p-value = 0.354
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -117218.86   50161.66
    sample estimates:
    mean of x mean of y 
     54484.81  88013.41 

#### b015xB73

``` r
data_sub <- data %>% filter(genotype %in% c("B73","b015","B73xb015"))
data_sub$sample <- rownames(data_sub)
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(count~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(count[NOR=="heterozygous"], count[NOR=="homozygous"], var.equal=FALSE))
```

        Bartlett test of homogeneity of variances

    data:  count by NOR
    Bartlett's K-squared = 5.0756, df = 1, p-value = 0.02427


        Welch Two Sample t-test

    data:  count[NOR == "heterozygous"] and count[NOR == "homozygous"]
    t = -2.3456, df = 5.3026, p-value = 0.06299
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -54451.236   2028.138
    sample estimates:
    mean of x mean of y 
     29911.38  56122.92 

#### b131xB73

``` r
data_sub <- data %>% filter(genotype %in% c("B73","b131","b131xB73"))
data_sub$sample <- rownames(data_sub)
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(count~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(count[NOR=="heterozygous"], count[NOR=="homozygous"], var.equal=TRUE))
```

        Bartlett test of homogeneity of variances

    data:  count by NOR
    Bartlett's K-squared = 1.0616, df = 1, p-value = 0.3029


        Two Sample t-test

    data:  count[NOR == "heterozygous"] and count[NOR == "homozygous"]
    t = 0.59773, df = 7, p-value = 0.5688
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -32377.43  54283.85
    sample estimates:
    mean of x mean of y 
     63050.44  52097.23 

#### B73xb172

``` r
data_sub <- data %>% filter(genotype %in% c("B73","b172","B73xb172"))
data_sub$sample <- rownames(data_sub)
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(count~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(count[NOR=="heterozygous"], count[NOR=="homozygous"], var.equal=TRUE))
```

    Bartlett test of homogeneity of variances

    data:  count by NOR
    Bartlett's K-squared = 0.73984, df = 1, p-value = 0.3897


        Two Sample t-test

    data:  count[NOR == "heterozygous"] and count[NOR == "homozygous"]
    t = 2.5169, df = 6, p-value = 0.04548
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
       1811.024 128442.070
    sample estimates:
    mean of x mean of y 
    117767.98  52641.44 

#### b172xB73

``` r
data_sub <- data %>% filter(genotype %in% c("B73","b172","b172xB73"))
data_sub$sample <- rownames(data_sub)
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(count~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(count[NOR=="heterozygous"], count[NOR=="homozygous"], var.equal=TRUE))
```

        Bartlett test of homogeneity of variances

    data:  count by NOR
    Bartlett's K-squared = 0.87935, df = 1, p-value = 0.3484


        Two Sample t-test

    data:  count[NOR == "heterozygous"] and count[NOR == "homozygous"]
    t = -0.22201, df = 7, p-value = 0.8306
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -42303.77  35041.90
    sample estimates:
    mean of x mean of y 
     49010.50  52641.44 

#### m047xMo17

``` r
data_sub <- data %>% filter(genotype %in% c("Mo17","m047","m047xMo17"))
data_sub$sample <- rownames(data_sub)
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(count~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(count[NOR=="heterozygous"], count[NOR=="homozygous"], var.equal=TRUE))
```

        Bartlett test of homogeneity of variances

    data:  count by NOR
    Bartlett's K-squared = 0.0048074, df = 1, p-value = 0.9447


        Two Sample t-test

    data:  count[NOR == "heterozygous"] and count[NOR == "homozygous"]
    t = 0.44316, df = 7, p-value = 0.671
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -107384.0  156917.3
    sample estimates:
    mean of x mean of y 
    111675.41  86908.75 

1.  

# Non-additive gene analysis

Compare parents with crosses so that differentially expressed genes
should be the non-additively expressed ones (diverge from mid-parent
values).

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

txi <- readRDS("data/rnaseq/txi.rds")
```

## B73, Mo17, B73xMo17

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR","heterozygous","homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>% rownames_to_column("geneID") %>% filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_B73_Mo17_B73xMo17.txt",
            quote=FALSE, row.names=FALSE, sep="\t")
```

663 DEGs

![](images/PCA_RNA_B73_Mo17_B73xMo17.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_B73xMo17_NA_genes.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_B73xMo17_NA_genes.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_B73xMo17_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_B73xMo17_NA_genes.png)

![](images/GO_MF_B73xMo17_NA_genes.png)

![](images/GO_CC_B73xMo17_NA_genes.png)

``` r
lp <- perform_GO(sigDEG$geneID)

lp[[1]]
lp[[2]]
lp[[3]]
```

## b015, B73, B73xb015

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("b015","B73","B73xb015")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())


# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR","heterozygous","homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>% rownames_to_column("geneID") %>% filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_B73_b015_B73xb015.txt",
            quote=FALSE, row.names=FALSE, sep="\t")
```

2325 DEGs

![](images/PCA_RNA_B73_b015_B73xb015.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_B73xb015_NA_genes.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_B73xb015_NA_genes.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_B73xb015_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_B73xb015_NA_genes.png)

![](images/GO_MF_B73xb015_NA_genes.png)

![](images/GO_CC_B73xb015_NA_genes.png)

### b015 vs B73xb015

Since these two samples are far away from other B73-like NILs, check
differential expressed genes between the NIL and backcross hybrid only.

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("b015","B73xb015")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())


# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR","heterozygous","homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>% rownames_to_column("geneID") %>% filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_b015_vs_B73xb015.txt",
            quote=FALSE, row.names=FALSE, sep="\t")
```

6309 DGEs!

![](images/PCA_RNA_b015_B73xb015.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_b015_vs_B73xb015_NA_genes.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_b015_vs_B73xb015_NA_genes.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_b015_vs_B73xb015_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_b015_vs_B73xb015_NA_genes.png)

![](images/GO_MF_b015_vs_B73xb015_NA_genes.png)

![](images/GO_CC_b015_vs_B73xb015_NA_genes.png)

### B73 vs B73xb015

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("B73","B73xb015")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())


# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR","heterozygous","homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>% rownames_to_column("geneID") %>% filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_B73_vs_B73xb015.txt",
            quote=FALSE, row.names=FALSE, sep="\t")
```

3013 DGEs!

![](images/PCA_RNA_b015_B73.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_B73_vs_B73xb015_NA_genes.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_B73_vs_B73xb015_NA_genes.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_B73_vs_B73xb015_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_B73_vs_B73xb015_NA_genes.png)

![](images/GO_CC_B73_vs_B73xb015_NA_genes.png)

![](images/GO_MF_B73_vs_B73xb015_NA_genes.png)

### Overlap

``` r
list_files <- c("sig_DEG_B73_b015_B73xb015.txt",
                "sig_DEG_b015_vs_B73xb015.txt", "sig_DEG_B73_vs_B73xb015.txt")

DEG_list <- list()

for (i in 1:length(list_files)){
  DEG_list[[list_files[[i]]]] <- read.csv(paste("data/rnaseq/",list_files[[i]], sep=""), sep="\t")
}

# Create a list of genes
DEG_list_geneID <- lapply(DEG_list, `[[`, "geneID")

# Rename
names(DEG_list_geneID) <- c("B73xb015","b015_vs_B73xb015","B73_vs_B73xb015")

venn_obj <- venn.diagram(
  x = DEG_list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

``` r
total=39091

res <- supertest(DEG_list_geneID, n=total)

plot(res, Layout="landscape", degree=1:3, sort.by="size", margin=c(0.5,5,1,2))
```

``` r
overlap <- Reduce(intersect, DEG_list_geneID)


lp <- perform_GO(overlap)
lp[[1]]
lp[[2]]
lp[[3]]
```

``` r
list_files <- c("sig_DEG_b015_vs_B73xb015.txt",
                "sig_DEG_B73_vs_B73xb015.txt")

DEG_list <- list()

for (i in 1:length(list_files)){
  DEG_list[[list_files[[i]]]] <- read.csv(paste("data/rnaseq/",list_files[[i]], sep=""), sep="\t")
}

# Create a list of genes
DEG_list_geneID <- lapply(DEG_list, `[[`, "geneID")

# Rename
names(DEG_list_geneID) <- c("b015_vs_B73xb015","B73_vs_B73xb015")

venn_obj <- venn.diagram(
  x = DEG_list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

Check 1652 overlap with

Check GO for the 1652 overlap

``` r
lp <- perform_GO(overlap(DEG_list_geneID$B73_vs_B73xb015, DEG_list_geneID$b015_vs_B73xb015)
lp[[1]]
lp[[2]]
lp[[3]]
```

``` r
list_files <- c("sig_DEG_B73_b015_B73xb015.txt",
                "sig_DEG_b015_vs_B73xb015.txt")

DEG_list <- list()

for (i in 1:length(list_files)){
  DEG_list[[list_files[[i]]]] <- read.csv(paste("data/rnaseq/",list_files[[i]], sep=""), sep="\t")
}

# Create a list of genes
DEG_list_geneID <- lapply(DEG_list, `[[`, "geneID")

# Rename
names(DEG_list_geneID) <- c("B73xb015","b015_vs_B73xb015")

venn_obj <- venn.diagram(
  x = DEG_list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

![](images/overlap_b015_vs_B73xb015_B73xb015_NA_analysis.png)

``` r
require(GeneOverlap)
overlap <- newGeneOverlap(DEG_list_geneID$B73_vs_B73xb015,
  DEG_list_geneID$b015_vs_B73xb015,
  genome.size = 39091
)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=3013
    listB size=6309
    Intersection size=1652
    Overlapping p-value=0e+00
    Jaccard Index=0.2

    GeneOverlap object:
    listA size=6309
    listB size=2325
    Intersection size=2067
    Overlapping p-value=0e+00
    Jaccard Index=0.3

88.9% (2067/2325) of the DEGs found in the triplet analysis are also
found in the b015 vs B73xb015 analysis, indicating that including B73 in
the DEG analysis still provide a similar core subset of DEGs.

## b131, B73, b131xB73

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
  colData = coldata,
  design = ~NOR
)


selection <- coldata %>%
  filter(genotype %in% c("b131", "B73", "b131xB73")) %>%
  pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind = TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values = col) +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR", "heterozygous", "homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>%
  rownames_to_column("geneID") %>%
  filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_b131_B73_b131xB73.txt",
  quote = FALSE, row.names = FALSE, sep = "\t"
)
```

167 DEGs

![](images/PCA_RNA_b131_B73_b131xB73.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_b131xB73_NA_genes.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_b131xB73_NA_genes.png",
  lp[[2]],
  width = 15,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_b131xB73_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_b131xB73_NA_genes.png)

![](images/GO_MF_b131xB73_NA_genes.png)

![](images/GO_CC_b131xB73_NA_genes.png)

## b172, B73, b172xB73

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>%
  filter(genotype %in% c("b172", "B73", "b172xB73")) %>%
  pull(sample)

dds <- dds[, colnames(dds) %in% selection]


vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values = col) +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())


# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR", "heterozygous", "homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>%
  rownames_to_column("geneID") %>%
  filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_b172_B73_b172xB73.txt",
  quote = FALSE, row.names = FALSE, sep = "\t"
)
```

Only 6 DEGs.

![](images/PCA_RNA_b172_b172xB73_B73.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_b172xB73_NA_genes.png",
  lp[[1]],
  width = 12,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_b172xB73_NA_genes.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_b172xB73_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_b172xB73_NA_genes.png)

![](images/GO_MF_b172xB73_NA_genes.png)

![](images/GO_CC_b172xB73_NA_genes.png)

## b172, B73, B73xb172

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
  colData = coldata,
  design = ~NOR
)


selection <- coldata %>%
  filter(genotype %in% c("b172", "B73", "B73xb172")) %>%
  pull(sample)

dds <- dds[, colnames(dds) %in% selection]


vsd <- vst(dds, blind = TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup = c("sample", "NOR"), returnData = TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77", "#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values = col) +
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR", "heterozygous", "homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>%
  rownames_to_column("geneID") %>%
  filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_b172_B73_B73xb172.txt",
  quote = FALSE, row.names = FALSE, sep = "\t"
)
```

297 DEGs.

![](images/PCA_RNA_B73_B73xb172_b172.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_B73xb172_NA_genes.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_B73xb172_NA_genes.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_B73xb172_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_B73xb172_NA_genes.png)

![](images/GO_MF_B73xb172_NA_genes.png)

![](images/GO_CC_B73xb172_NA_genes.png)

## b172, B73, B73xb172, b172xB73

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
  colData = coldata,
  design = ~NOR
)


selection <- coldata %>%
  filter(genotype %in% c("b172", "B73", "B73xb172", "b172xB73")) %>%
  pull(sample)

dds <- dds[, colnames(dds) %in% selection]


vsd <- vst(dds, blind = TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup = c("sample", "NOR"), returnData = TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77", "#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values = col) +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())


# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR", "heterozygous", "homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>%
  rownames_to_column("geneID") %>%
  filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_b172_B73_B73xb172_b172xB73.txt",
  quote = FALSE, row.names = FALSE, sep = "\t"
)
```

227 DEGs

![](images/PCA_RNA_b172_B73_B73xb172_b172xB73.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_B73xb172_b172xB73_NA_genes.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_B73xb172_b172xB73_NA_genes.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_B73xb172_b172xB73_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_B73xb172_b172xB73_NA_genes.png)

![](images/GO_MF_B73xb172_b172xB73_NA_genes.png)

![](images/GO_CC_B73xb172_b172xB73_NA_genes.png)

## Mo17, m047, m047xMo17

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
  colData = coldata,
  design = ~NOR
)

selection <- coldata %>%
  filter(genotype %in% c("Mo17", "m047", "m047xMo17")) %>%
  pull(sample)

dds <- dds[, colnames(dds) %in% selection]


vsd <- vst(dds, blind = TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup = c("sample", "NOR"), returnData = TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))


col <- c("#1b9e77", "#d95f02")

p1 <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA gene expression") +
  theme_bw() +
  scale_color_manual(values = col) +
  geom_text(size = 3) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())


# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR", "heterozygous", "homozygous"))

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>%
  rownames_to_column("geneID") %>%
  filter(padj < 0.05)

write.table(sigDEG, "data/rnaseq/sig_DEG_Mo17_m047_m047xMo17.txt",
  quote = FALSE, row.names = FALSE, sep = "\t"
)
```

28 DEGs

![](images/PCA_RNA_Mo17_m047_m047xMo17.png)

``` r
lp <- perform_GO(sigDEG$geneID)

ggsave(
  "images/GO_BP_m047xMo17_NA_genes.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_m047xMo17_NA_genes.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_m047xMo17_NA_genes.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_m047xMo17_NA_genes.png)

![](images/GO_MF_m047xMo17_NA_genes.png)

![](images/GO_CC_m047xMo17_NA_genes.png)

## Overlap NA genes

sig_DEG_b131_B73_b131xB73.txt sig_DEG_b172_B73_b172xB73.txt
sig_DEG_b172_B73_B73xb172.txt sig_DEG_b172_B73_B73xb172_b172xB73.txt
sig_DEG_B73_b015_B73xb015.txt sig_DEG_B73_Mo17_B73xMo17.txt
sig_DEG_Mo17_m047_m047xMo17.txt

Use combined reciprocal b172_B73_B73xb172_b172xB73 (227 DEGs).

``` r
list_files <- c(
  "sig_DEG_B73_Mo17_B73xMo17.txt",
  "sig_DEG_B73_b015_B73xb015.txt",
  "sig_DEG_b131_B73_b131xB73.txt",
  "sig_DEG_b172_B73_B73xb172.txt",
  "sig_DEG_b172_B73_b172xB73.txt",
  "sig_DEG_Mo17_m047_m047xMo17.txt"
)

DEG_list <- list()

for (i in 1:length(list_files)) {
  DEG_list[[list_files[[i]]]] <- read.csv(paste("data/rnaseq/", list_files[[i]], sep = ""), sep = "\t")
}

# Create a list of genes
DEG_list_geneID <- lapply(DEG_list, `[[`, "geneID")

# Rename
names(DEG_list_geneID) <- c("B73xMo17", "B73xb015", "b131xB73", "B73xb172", "b172xB73", "m047xMo17")

total <- 39091

res <- supertest(DEG_list_geneID, n = total)

plot(res, Layout = "landscape", degree = 2:4, sort.by = "size", margin = c(0.5, 5, 1, 2))
```

``` r
list_files <- c("sig_DEG_B73_Mo17_B73xMo17.txt",
                "sig_DEG_B73_b015_B73xb015.txt",
                "sig_DEG_b131_B73_b131xB73.txt",
                "sig_DEG_b172_B73_B73xb172_b172xB73.txt",
                "sig_DEG_Mo17_m047_m047xMo17.txt")

DEG_list <- list()

for (i in 1:length(list_files)){
  DEG_list[[list_files[[i]]]] <- read.csv(paste("data/rnaseq/",list_files[[i]], sep=""), sep="\t")
}

# Create a list of genes
DEG_list_geneID <- lapply(DEG_list, `[[`, "geneID")

# Rename
names(DEG_list_geneID) <- c("B73xMo17","B73xb015","b131xB73","B73xb172","m047xMo17")

total=39091

res <- supertest(DEG_list_geneID, n=total)

plot(res, Layout="landscape", degree=2:4, sort.by="size", margin=c(0.5,5,1,2))
```

![](images/upset_plot_DEG.png)

``` r
venn_obj <- venn.diagram(
  x = DEG_list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

``` r
# Union of NA genes across all backcross hybrids
DEG_NILs <- union(DEG_list_geneID$m047xMo17, DEG_list_geneID$B73xb172, DEG_list_geneID$B73xb015, DEG_list_geneID$b131xB73)
# 2617

# Overlap with F1 NA genes
DEG_NILs_F1 <- intersect(DEG_list_geneID$B73xMo17, DEG_NILs)
# 197

# Calculate probability of intersect
require(GeneOverlap)

gs=39091

overlap <-  newGeneOverlap(DEG_NILs,DEG_list_geneID$B73xMo17 , genome.size = gs)
print(testGeneOverlap(overlap))
```

    Detailed information about this GeneOverlap object:
    listA size=2617, e.g. Zm00001eb002680 Zm00001eb004670 Zm00001eb013940
    listB size=661, e.g. Zm00001eb000750 Zm00001eb002680 Zm00001eb002690
    Intersection size=197, e.g. Zm00001eb002680 Zm00001eb023950 Zm00001eb051620
    Union size=3081, e.g. Zm00001eb002680 Zm00001eb004670 Zm00001eb013940
    Genome size=39091
    # Contingency Table:
          notA  inA
    notB 36010 2420
    inB    464  197
    Overlapping p-value=1.1e-74
    Odds ratio=6.3
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.1

``` r
require(RVenn)

set_genes <- list(DEG_NILs, DEG_list_geneID$B73xMo17)
set_genes <- Venn(set_genes)
names(set_genes@sets) <- c("NILs", "F1")
ggvenn(set_genes, fill = c("#BCD35F","#DEAA87")) + theme_void()
```

![](images/venn_diagram_NIL_F1_DEGs.png)

Without B73xMo17

``` r
DEG_list_geneID_wo_B73xMo17 <- DEG_list_geneID
DEG_list_geneID_wo_B73xMo17$B73xMo17 <- NULL


venn_obj <- venn.diagram(
  x = DEG_list_geneID_wo_B73xMo17,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

``` r
DEG_list_geneID_wo_B73xMo17_m047 <- DEG_list_geneID
DEG_list_geneID_wo_B73xMo17_m047$B73xMo17 <- NULL
DEG_list_geneID_wo_B73xMo17_m047$m047xMo17 <- NULL


venn_obj <- venn.diagram(
  x = DEG_list_geneID_wo_B73xMo17_m047,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

8 NA genes are common across the 3 B73-NOR NIL

``` r
total=39091

res <- supertest(DEG_list_geneID_wo_B73xMo17_m047, n=total)

plot(res, Layout="landscape", degree=2:4, sort.by="size", margin=c(0.5,5,1,2))
```

``` r
writeLines(Reduce(intersect, DEG_list_geneID_wo_B73xMo17_m047))
```

Zm00001eb011930 Zm00001eb044860 Zm00001eb093890 Zm00001eb119410
Zm00001eb121900 Zm00001eb158040 Zm00001eb182130 Zm00001eb182980

###### Expression of the 8 overlapping genes

``` r
overlap_8_genes <- Reduce(intersect, DEG_list_geneID_wo_B73xMo17_m047)

# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

txi <- readRDS("data/rnaseq/txi.rds")

# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)

list_plots <- list()

for (i in 1:length(overlap_8_genes)){
  list_plots[[i]] <- plot_gene(overlap_8_genes[i])
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 4)

ggsave(
  "images/expression_8_NA_overlapping_genes.png",
  combined,
  width = 18,
  height = 18,
  dpi = 300
)
```

![](images/expression_8_NA_overlapping_genes.png)

#### Overlap without b015

``` r
list_files <- c("sig_DEG_B73_Mo17_B73xMo17.txt",
                "sig_DEG_b131_B73_b131xB73.txt",
                "sig_DEG_b172_B73_B73xb172_b172xB73.txt",
                "sig_DEG_Mo17_m047_m047xMo17.txt")

DEG_list <- list()

for (i in 1:length(list_files)){
  DEG_list[[list_files[[i]]]] <- read.csv(paste("data/rnaseq/",list_files[[i]], sep=""), sep="\t")
}

# Create a list of genes
DEG_list_geneID <- lapply(DEG_list, `[[`, "geneID")

# Rename
names(DEG_list_geneID) <- c("B73xMo17","b131xB73","B73xb172","m047xMo17")

total=39091

res <- supertest(DEG_list_geneID, n=total)

plot(res, Layout="landscape", degree=2:4, sort.by="size", margin=c(0.5,5,1,2))
```

``` r
DEG_NILs <- union(DEG_list_geneID$m047xMo17, DEG_list_geneID$B73xb172, DEG_list_geneID$b131xB73)
# 384

require(RVenn)

set_genes <- list(DEG_NILs, DEG_list_geneID$B73xMo17)
set_genes <- Venn(set_genes)
names(set_genes@sets) <- c("NILs", "F1")
ggvenn(set_genes, fill = c("#BCD35F","#DEAA87")) + theme_void()
```

``` r
# Calculate probability of intersect
require(GeneOverlap)

gs=39091

overlap <-  newGeneOverlap(DEG_NILs,DEG_list_geneID$B73xMo17 , genome.size = gs)
print(testGeneOverlap(overlap))
```

    Detailed information about this GeneOverlap object:
    listA size=384, e.g. Zm00001eb002680 Zm00001eb004670 Zm00001eb013940
    listB size=663, e.g. Zm00001eb000750 Zm00001eb002680 Zm00001eb002690
    Intersection size=86, e.g. Zm00001eb002680 Zm00001eb023950 Zm00001eb051620
    Union size=961, e.g. Zm00001eb002680 Zm00001eb004670 Zm00001eb013940
    Genome size=39091
    # Contingency Table:
          notA inA
    notB 38130 298
    inB    577  86
    Overlapping p-value=5.5e-70
    Odds ratio=19.1
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.1

Still significant

### GO analysis overlap

#### 197 DEG overlap

``` r
lp <- perform_GO(DEG_NILs_F1)

lp[[1]]
lp[[2]]
lp[[3]]
#lp[[4]]

# Save results
lp[[4]]@data
```

![](images/GO_BP_197_NA_genes.png) ![](images/GO_MF_197_NA_genes.png)

![](images/GO_CC_197_NA_genes.png)

``` r
list_ego_results <- ego_analysis(DEG_NILs_F1)

# Turn list of enrichResult objects into one dataframe
df_ego_analysis <- enrichResult2dataframe(list_ego_results)

# Keep only significant hits (here I use alpha risk 5%)
df_ego_analysis_significant <- df_ego_analysis %>% dplyr::filter(p.adjust < 0.05)

df_ego_analysis_significant_revigo <- df_ego_analysis_significant %>%
  dplyr::select(ID, p.adjust)

write_delim(df_ego_analysis_significant_revigo, 
  "data/df_ego_analysis_significant_revigo_197_NA_genes.txt", delim="\t", col_names = F)
```

``` r
df_BP <- lp[[1]]@data

gene_GO0006364 <- df_BP %>% filter(ID=="GO:0006364") %>% 
        dplyr::select(geneID) %>% str_split("/") %>% unlist()

# 12 genes
gene_GO0006364
```

``` r
plot_gene(gene_GO0006364[[1]])
plot_gene(gene_GO0006364[[2]]) # Keep
plot_gene(gene_GO0006364[[3]]) 
plot_gene(gene_GO0006364[[4]]) 
plot_gene(gene_GO0006364[[5]]) 
plot_gene(gene_GO0006364[[6]]) # Keep
plot_gene(gene_GO0006364[[7]]) 
plot_gene(gene_GO0006364[[8]]) 
plot_gene(gene_GO0006364[[9]]) 
plot_gene(gene_GO0006364[[10]]) 
plot_gene(gene_GO0006364[[11]]) # Keep
plot_gene(gene_GO0006364[[12]]) 

for (i in 1:12){
  print(plot_gene(gene_GO0006364[[i]]))
}
```

``` r
list_files <- c("sig_DEG_B73_Mo17_B73xMo17.txt",
                "sig_DEG_b131_B73_b131xB73.txt",
                "sig_DEG_b172_B73_B73xb172_b172xB73.txt",
                "sig_DEG_Mo17_m047_m047xMo17.txt")

DEG_list <- list()

for (i in 1:length(list_files)){
  DEG_list[[list_files[[i]]]] <- read.csv(paste("data/rnaseq/",list_files[[i]], sep=""), sep="\t")
}

# Create a list of genes
DEG_list_geneID <- lapply(DEG_list, `[[`, "geneID")

# Rename
names(DEG_list_geneID) <- c("B73xMo17","b131xB73","B73xb172","m047xMo17")

venn_obj <- venn.diagram(
  x = DEG_list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 1.1, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

![](images/overlap_NA_genes_crosses.png)

#### 2617 NILs DEGs

``` r
lp <- perform_GO(DEG_NILs)

lp[[1]]
lp[[2]]
lp[[3]]
lp[[4]]
```

#### 663 B73xMo17 DEGs

``` r
lp <- perform_GO(DEG_list_geneID$B73xMo17)

lp[[1]]
lp[[2]]
lp[[3]]
lp[[4]]
```

#### Overlap DEGs with introgressed genes

``` r
list_introgressed_genes_all <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

list_files <- c("sig_DEG_B73_b015_B73xb015.txt",
                "sig_DEG_B73_Mo17_B73xMo17.txt",
                "sig_DEG_b131_B73_b131xB73.txt",
                "sig_DEG_b172_B73_B73xb172_b172xB73.txt",
                "sig_DEG_Mo17_m047_m047xMo17.txt")

DEG_list <- list()

for (i in 1:length(list_files)){
  DEG_list[[list_files[[i]]]] <- read.csv(paste("data/rnaseq/",list_files[[i]], sep=""), sep="\t")
}
```

##### 2617 overlapping NA genes

``` r
DEG_NILs <- union(DEG_list_geneID$m047xMo17, DEG_list_geneID$B73xb172, DEG_list_geneID$B73xb015, DEG_list_geneID$b131xB73)

require(GeneOverlap)
overlap <- newGeneOverlap(DEG_NILs,unique(unlist(list_introgressed_genes_all)), genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=2617
    listB size=7376
    Intersection size=474
    Overlapping p-value=0.85
    Jaccard Index=0.0

##### 197 overlapping NA genes

``` r
require(GeneOverlap)
overlap <- newGeneOverlap(DEG_NILs_F1, unique(unlist(list_introgressed_genes_all)), genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=86
    listB size=7376
    Intersection size=20
    Overlapping p-value=0.18
    Jaccard Index=0.0

Only 2 overlapping

##### b015

``` r
require(GeneOverlap)
overlap <- newGeneOverlap(DEG_list$sig_DEG_B73_b015_B73xb015.txt$geneID,list_introgressed_genes_all$b015, genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=2325
    listB size=2304
    Intersection size=114
    Overlapping p-value=0.99
    Jaccard Index=0.0

##### b131

``` r
require(GeneOverlap)
overlap <- newGeneOverlap(DEG_list$sig_DEG_b131_B73_b131xB73.txt$geneID,list_introgressed_genes_all$b131, genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=167
    listB size=2471
    Intersection size=18
    Overlapping p-value=0.019
    Jaccard Index=0.0

##### b172

``` r
require(GeneOverlap)
overlap <- newGeneOverlap(DEG_list$sig_DEG_b172_B73_B73xb172_b172xB73.txt$geneID,list_introgressed_genes_all$b172, genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=227
    listB size=2356
    Intersection size=14
    Overlapping p-value=0.5
    Jaccard Index=0.0

``` r
sig_DEG_b172_B73_B73xb172 <- read.csv("data/rnaseq/sig_DEG_b172_B73_B73xb172.txt", sep="\t")
overlap <- newGeneOverlap(sig_DEG_b172_B73_B73xb172$geneID ,list_introgressed_genes_all$b172, genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=297
    listB size=2356
    Intersection size=14
    Overlapping p-value=0.86
    Jaccard Index=0.0

``` r
sig_DEG_b172_B73_b172xB73 <- read.csv("data/rnaseq/sig_DEG_b172_B73_b172xB73.txt", sep="\t")
overlap <- newGeneOverlap(sig_DEG_b172_B73_b172xB73$geneID ,list_introgressed_genes_all$b172, genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=6
    listB size=2356
    Intersection size=0
    Overlapping p-value=1
    Jaccard Index=0.0

##### m047

``` r
require(GeneOverlap)
overlap <- newGeneOverlap(DEG_list$sig_DEG_Mo17_m047_m047xMo17.txt$geneID,list_introgressed_genes_all$m047, genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=28
    listB size=2352
    Intersection size=2
    Overlapping p-value=0.51
    Jaccard Index=0.0

##### All

``` r
# 3083

# Remove canonical hybrid
DEG_list_without_F1 <- DEG_list

DEG_list_without_F1$sig_DEG_B73_Mo17_B73xMo17.txt <- NULL

# 2617
DEG_list_geneID <- unique(unlist(lapply(DEG_list_without_F1, `[[`, "geneID")))

# 7376
list_introgressed_genes <- unique(unlist(list_introgressed_genes_all))

overlap <- newGeneOverlap(DEG_list_geneID, list_introgressed_genes, genome.size=39091)
testGeneOverlap(overlap)
```

    GeneOverlap object:
    listA size=2617
    listB size=7376
    Intersection size=474
    Overlapping p-value=0.85
    Jaccard Index=0.0

1.  

# Deviation from the mid-parent value (DMP) analysis

Use strategy of Xu et al 2026:

> The middle-parent heterosis (MPH) for each phenotypic trait was
> calculated using the formula MPH=(F1−mp)/mp, where F1 represents the
> phenotypic value of the hybrid and mp is the average value derived
> from the two parental lines. Similarly, for gene expression, the
> deviation from the mid-parent value (DMP) was calculated using the
> same formula as MPH. Only genes with FPKM values greater than 1 in
> both parental lines and their corresponding hybrids were included in
> the analysis. Additionally, each gene’s DMP value was retained only if
> the missing rate across the entire population was below 30%. We chose
> to quantify gene expression dominance using mid-parent deviation (DMP)
> rather than high-parent deviation (DHP) because DMP provides a
> statistically balanced measure of deviation from additive inheritance.

Calculate similarly MPH for each triplet, discarding genes with 0 read
count values.

## Functions

``` r
# Function to calculate MPH (=DMP) for a given triplet
# Return a vector of DMP values with geneID as names

dmp_calculation <- function(dds, P1, P2, F1) {
  # Keep only wanted genotypes
  selection <- coldata %>%
    filter(genotype %in% c(P1, P2, F1)) %>%
    pull(sample)

  # Subset dds
  dds_sub <- dds[, colnames(dds) %in% selection]

  # Get normalized read count
  cts_norm <- counts(dds_sub, normalized = TRUE)

  # Get rid of genes that have no read count in any of the 9 libraries
  cts_norm_filtered <- cts_norm[rowSums(cts_norm > 1) == 9, ]

  # Calculate mean values of the 3 replicates
  P1_mean <- rowSums(cts_norm_filtered[, c(paste(P1, "_1", sep = ""), paste(P1, "_2", sep = ""), paste(P1, "_3", sep = ""))]) / 3
  P2_mean <- rowSums(cts_norm_filtered[, c(paste(P2, "_1", sep = ""), paste(P2, "_2", sep = ""), paste(P2, "_3", sep = ""))]) / 3
  F1_mean <- rowSums(cts_norm_filtered[, c(paste(F1, "_1", sep = ""), paste(F1, "_2", sep = ""), paste(F1, "_3", sep = ""))]) / 3

  # Mid-parent value
  MP <- (P1_mean + P2_mean) / 2

  MPH <- (F1_mean - MP) / MP

  return(MPH)
}

# Plot DMP value of all genes, from low to high, given in a vector generated by dmp_calculation
# Additional list_highlight to visualize with vertical lines a subset of genes
plot_DMP <- function(dmp_list, list_highlight=FALSE, title=NULL){
  
  df1 <- as.data.frame(dmp_list)
  df1 <- df1 %>% rownames_to_column("geneID")
  colnames(df1) <- c("geneID","DMP")
  df1$geneID <- as.factor(df1$geneID)
  
  if(is.null(title)){
      ggtitle <- "Plot DMP"
  } else {
    ggtitle <- title
  }
  
  if(is.vector(list_highlight)){
    
    idx <- df1$geneID %in% list_highlight
    # All 9 are in there
    df_ref <- df1[idx,]
    
    p1 <- ggplot(df1, aes(fct_reorder(geneID, DMP, .desc=FALSE), DMP, group=1)) + 
      geom_line() + 
      geom_vline(data=df_ref, aes(xintercept = geneID)) +
      scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
      theme(axis.text.x=element_blank(), axis.ticks.x=element_blank()) +
      xlab("GeneID") + 
      ggtitle(ggtitle) +
            theme(
        axis.text.x=element_blank(), 
        axis.ticks.x=element_blank(),
        axis.text.y = element_text(color="black"),
        plot.title = element_text(hjust = 0.5), 
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.line = element_line(colour = "black")
        ) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "black")
  
    } else if(list_highlight==FALSE) {
      
    p1 <- ggplot(df1, aes(fct_reorder(geneID, DMP, .desc=FALSE), DMP, group=1)) +
      geom_line() + 
      scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
      xlab("GeneID") + 
      ggtitle(ggtitle) +
      theme(
        axis.text.x=element_blank(), 
        axis.ticks.x=element_blank(),
        axis.text.y = element_text(color="black"),
        plot.title = element_text(hjust = 0.5), 
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(), 
        axis.line = element_line(colour = "black")
        ) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "black")
  }
  
  return(p1)
}
```

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

txi <- readRDS("data/rnaseq/txi.rds")

dds <- DESeqDataSetFromTximport(txi,
                colData = coldata,
                design = ~ genotype)

dds <- DESeq(dds)

dmp_list <- list()

dmp_list[[1]] <- dmp_calculation(dds, "B73", "Mo17","B73xMo17")
dmp_list[[2]] <- dmp_calculation(dds, "b015", "B73","B73xb015")
dmp_list[[3]] <- dmp_calculation(dds, "b131", "B73","b131xB73")
dmp_list[[4]] <- dmp_calculation(dds, "b172", "B73","b172xB73")
dmp_list[[5]] <- dmp_calculation(dds, "b172", "B73","B73xb172")
dmp_list[[6]] <- dmp_calculation(dds, "Mo17", "m047","m047xMo17")

names(dmp_list) <- c("B73xMo17","B73xb015",
                     "b131xB73","b172xB73","B73xb172","m047xMo17")

dmp_list_clean_sorted <- lapply(dmp_list, function(x) sort(x, decreasing = F))

saveRDS(dmp_list_clean_sorted,"data/rnaseq/dmp_list.Rds")
```

Check how many genes are above 0 (higher expression in hybrid) vs below
0 (lower expression in hybrid)

``` r
dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

lapply(dmp_list, function(x) sum(x<0))
```

``` r
lapply(dmp_list, function(x) sum(x>0))
```

## 9 housekeeping genes

``` r
dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

housekeeping_genes_Xu_2026 <- c("Zm00001eb350890","Zm00001eb350900","Zm00001eb297070","Zm00001eb377750","Zm00001eb191020","Zm00001eb105540","Zm00001eb237090","Zm00001eb076610","Zm00001eb159420","Zm00001eb270840")

list_plots <- list()

for (i in 1:length(dmp_list)){
  list_plots[[i]] <- plot_DMP(dmp_list[i], list_highlight=housekeeping_genes_Xu_2026, title=names(dmp_list[i]))
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 3)

ggsave(
  "images/DMP_9_housekeeping_highlight_plots.png",
  combined,
  width = 9,
  height = 9,
  dpi = 300
)


ggsave(
  "images/DMP_9_housekeeping_highlight_plots.pdf",
  combined,
  width = 9,
  height = 9
)
```

![](images/DMP_9_housekeeping_highlight_plots.png)

The housekeeping genes are not the complete tails but still high
variation compared to Figure 1f of Xu et al 2026 paper.

![](images/xu_2026_fig1f.png)

## ZmR1 (Zm00001eb429330)

ZmR1 is shown to be upregulated in many hybrids in Xu et al 2026. Check
if it is the case here.

``` r
dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

list_plots <- list()

for (i in 1:length(dmp_list)){
  list_plots[[i]] <- plot_DMP(dmp_list[i], list_highlight=c("Zm00001eb429330"), title=names(dmp_list[i]))
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 3)

ggsave(
  "images/DMP_ZmR1_highlight_plots.png",
  combined,
  width = 18,
  height = 18,
  dpi = 300
)
```

![](images/DMP_ZmR1_highlight_plots.png)

ZmR1 is a positive NA gene apart from cross B73xb172.

## Tail of the distribution

Take the 2.5% on each side of the tail

``` r
dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

list_top_DMP <- list()

# canonical F1:

quantile_values <- lapply(dmp_list, function(x) quantile(x, 0.975))

for (i in 1:6){
  list_top_DMP[[i]] <- dmp_list[[i]][dmp_list[[i]] > quantile_values[[i]]]
}

names(list_top_DMP) <- names(dmp_list)

list_bottom_DMP <- list()

quantile_values <- lapply(dmp_list, function(x) quantile(x, 0.025))

for (i in 1:6){
  list_bottom_DMP[[i]] <- dmp_list[[i]][dmp_list[[i]] < quantile_values[[i]]]
}

names(list_bottom_DMP) <- names(dmp_list)

saveRDS(list_top_DMP, "data/rnaseq/list_top_DMP.Rds")
saveRDS(list_bottom_DMP, "data/rnaseq/list_bottom_DMP.Rds")
```

Show on each plot

``` r
list_top_DMP <- readRDS("data/rnaseq/list_top_DMP.Rds")
list_bottom_DMP <- readRDS("data/rnaseq/list_bottom_DMP.Rds")

dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

list_border_genes_top <- lapply(list_top_DMP, function(x) names(x[1]))
list_border_genes_bottom <- lapply(list_bottom_DMP, function(x) names(tail(x, n=1)))

list_plots <- list()

for (i in 1:length(dmp_list)){
  list_plots[[i]] <- plot_DMP(dmp_list[i], list_highlight=c(list_border_genes_top[[i]], list_border_genes_bottom[[i]]), title=names(dmp_list[i]))
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 3)

ggsave(
  "images/DMP_highlight_quantiles_plots.png",
  combined,
  width = 9,
  height = 9,
  dpi = 300
)

ggsave(
  "images/DMP_highlight_quantiles_plots.pdf",
  combined,
  width = 9,
  height = 9
) 
```

![](images/DMP_highlight_quantiles_plots.png)

## NA all vs NA introgressed genes

DMP values for introgressed genes vs all.

``` r
list_introgressed_genes_all <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

list_introgressed_genes_all_unique <- unique(unlist(list_introgressed_genes_all))


dmp_list_introgressed <- list()

dmp_list_introgressed[[1]] <- dmp_list$B73xb015[list_introgressed_genes_all$b015]

dmp_list_introgressed[[2]] <- dmp_list$b131xB73[list_introgressed_genes_all$b131]
  
dmp_list_introgressed[[3]] <- dmp_list$B73xb172[list_introgressed_genes_all$b172]

dmp_list_introgressed[[4]] <- dmp_list$b172xB73[list_introgressed_genes_all$b172]

dmp_list_introgressed[[5]] <- dmp_list$m047xMo17[list_introgressed_genes_all$m047]

# Remove NA
dmp_list_introgressed <- lapply(dmp_list_introgressed, function(x) x[is.finite(x)])

names(dmp_list_introgressed) <- c("B73xb015","b131xB73","B73xb172","b172xB73","m047xMo17")

t.test(dmp_list$B73xb015, dmp_list_introgressed$B73xb015, var.equal=FALSE)
t.test(dmp_list$b131xB73, dmp_list_introgressed$b131xB73, var.equal=FALSE)
t.test(dmp_list$B73xb172, dmp_list_introgressed$B73xb172, var.equal=FALSE)
t.test(dmp_list$b172xB73, dmp_list_introgressed$b172xB73, var.equal=FALSE)
t.test(dmp_list$m047xMo17, dmp_list_introgressed$m047xMo17, var.equal=FALSE)
```

        Welch Two Sample t-test

    data:  dmp_list$B73xb015 and dmp_list_introgressed$B73xb015
    t = 0.30036, df = 1703.4, p-value = 0.7639
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -0.01893113  0.02577778
    sample estimates:
     mean of x  mean of y 
    0.04142941 0.03800608 


        Welch Two Sample t-test

    data:  dmp_list$b131xB73 and dmp_list_introgressed$b131xB73
    t = 0.79772, df = 1720.1, p-value = 0.4251
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -0.006181072  0.014655909
    sample estimates:
     mean of x  mean of y 
    0.02177324 0.01753582 


        Welch Two Sample t-test

    data:  dmp_list$B73xb172 and dmp_list_introgressed$B73xb172
    t = 1.6142, df = 1535.5, p-value = 0.1067
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -0.002023608  0.020833136
    sample estimates:
     mean of x  mean of y 
    0.02832386 0.01891909 


        Welch Two Sample t-test

    data:  dmp_list$b172xB73 and dmp_list_introgressed$b172xB73
    t = 0.064557, df = 1510.1, p-value = 0.9485
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -0.00971665  0.01037799
    sample estimates:
     mean of x  mean of y 
    0.01599737 0.01566670 


        Welch Two Sample t-test

    data:  dmp_list$m047xMo17 and dmp_list_introgressed$m047xMo17
    t = 1.6737, df = 1648.7, p-value = 0.09437
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -0.001361564  0.017206275
    sample estimates:
     mean of x  mean of y 
    0.01358931 0.00566695 

## Overlap tail NA genes

### Top NA genes

``` r
list_top_DMP <- readRDS("data/rnaseq/list_top_DMP.Rds")

# Create a list of genes
list_top_DMP_geneID <- lapply(list_top_DMP, names)

total=39091

res <- supertest(list_top_DMP_geneID, n=total)

plot(res, Layout="landscape", degree=2:6, sort.by="size", margin=c(0.5,5,1,2))
```

``` r
subset <- list_top_DMP_geneID[2:6]

venn_obj <- venn.diagram(
  x = subset,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 1.1, cat.fontface = "bold"
)

grid.newpage()
png("images/overlap_top_NA_5_NILs.png", width = 2000, height = 1500, res = 300)
grid.draw(venn_obj)
dev.off()
```

![](images/overlap_top_NA_5_NILs.png)

``` r
subset <- list_top_DMP_geneID[3:6]

venn_obj <- venn.diagram(
  x = subset,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 1.1, cat.fontface = "bold"
)

grid.newpage()
png("images/overlap_top_NA_4_NILs.png", width = 2000, height = 1500, res = 300)
grid.draw(venn_obj)
dev.off()

grid.newpage()
pdf("images/overlap_top_NA_4_NILs.pdf", width = 7, height = 5)
grid.draw(venn_obj)
dev.off()
```

![](images/overlap_top_NA_4_NILs.png)

Overlap of all top NA from NILs and the F1 hybrid

``` r
subset <- list(list_top_DMP_geneID[[1]], unique(unlist(list_top_DMP_geneID[2:6])))

names(subset) <- c("B73xMo17","NIL_crosses")


venn_obj <- venn.diagram(
  x = subset,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 1.1, cat.fontface = "bold"
)
grid.newpage()
grid.draw(venn_obj)
```

``` r
gs=39091

overlap <-  newGeneOverlap(subset$NIL_crosses,subset$B73xMo17 , genome.size = gs)
print(testGeneOverlap(overlap))
```

    Detailed information about this GeneOverlap object:
    listA size=2149, e.g. Zm00001eb185260 Zm00001eb414810 Zm00001eb393680
    listB size=569, e.g. Zm00001eb293690 Zm00001eb256060 Zm00001eb256100
    Intersection size=333, e.g. Zm00001eb414810 Zm00001eb111750 Zm00001eb383670
    Union size=2385, e.g. Zm00001eb185260 Zm00001eb414810 Zm00001eb393680
    Genome size=39091
    # Contingency Table:
          notA  inA
    notB 36706 1816
    inB    236  333
    Overlapping p-value=3.8e-270
    Odds ratio=28.5
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.1

``` r
overlap <- Reduce(intersect, list_top_DMP_geneID[3:6])

writeLines(overlap)
```

Zm00001eb031210 Zm00001eb417350 Zm00001eb088220 Zm00001eb071010
Zm00001eb018640 Zm00001eb006430 Zm00001eb418130 Zm00001eb415430
Zm00001eb085620 Zm00001eb087570 Zm00001eb375120 Zm00001eb425130
Zm00001eb371550 Zm00001eb188280 Zm00001eb318570 Zm00001eb002380
Zm00001eb230410

#### Overlap 17 genes with introgressed genes

Are these 17 genes introgressed

``` r
list_top_DMP <- readRDS("data/rnaseq/list_top_DMP.Rds")

# Create a list of genes
list_top_DMP_geneID <- lapply(list_top_DMP, names)

list_introgressed_genes_all <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

list_introgressed_genes_all_unique <- unique(unlist(list_introgressed_genes_all))

overlap <- Reduce(intersect, list_top_DMP_geneID[3:6])

gs=39091

overlap_test <-  newGeneOverlap(list_introgressed_genes_all_unique,overlap , genome.size = gs)
print(testGeneOverlap(overlap_test))
```

    Detailed information about this GeneOverlap object:
    listA size=7376, e.g. Zm00001eb109780 Zm00001eb115650 Zm00001eb115660
    listB size=17, e.g. Zm00001eb031210 Zm00001eb417350 Zm00001eb088220
    Intersection size=1, e.g. Zm00001eb031210
    Union size=7392, e.g. Zm00001eb109780 Zm00001eb115650 Zm00001eb115660
    Genome size=39091
    # Contingency Table:
          notA  inA
    notB 31699 7375
    inB     16    1
    Overlapping p-value=0.97
    Odds ratio=0.3
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.0

``` r
gene_info <- read.delim("data/annotations/gene.clean.bed", header=FALSE)
names(gene_info) <- c("chr","start","end","geneID")


table(gene_info %>% filter(geneID %in% overlap) %>% pull(chr))
```

``` r
annotation <- gene_info %>% dplyr::filter(geneID %in% overlap) %>% dplyr::select(geneID,chr,start,end)

chr <- rep(paste0("chr", 1:10), 1)

start <- rep("1",10)

end <- c("308452471", "243675191", "238017767", "250330460", "226353449",
"181357234", "185808916", "182411202", "163004744", "152435371")

centromere <- c("137652500","96730000","87245000","109920000",
"105270000","59037500","56967500","51440000","56332500","51735000")

chromoMap_file <- data.frame(chr, as.integer(start), as.integer(end), as.integer(centromere))


chromoMap(list(chromoMap_file),list(annotation))
```

#### GO 17 genes overlap

``` r
overlap <- Reduce(intersect, list_top_DMP_geneID[3:6])

lp <- perform_GO(overlap)

ggsave(
  "images/GO_BP_DMP_top_quantiles_plots.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_DMP_top_quantiles_plots.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_DMP_top_quantiles_plots.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_DMP_top_quantiles_plots.png)
![](images/GO_MF_DMP_top_quantiles_plots.png)
![](images/GO_CC_DMP_top_quantiles_plots.png)

### Bottom NA genes

``` r
list_bottom_DMP <- readRDS("data/rnaseq/list_bottom_DMP.Rds")

# Create a list of genes
list_bottom_DMP_geneID <- lapply(list_bottom_DMP, names)

total=39091

res <- supertest(list_bottom_DMP_geneID, n=total)

plot(res, Layout="landscape", degree=2:5, sort.by="size", margin=c(0.5,5,1,2))
```

``` r
subset <- list_bottom_DMP_geneID[2:6]

venn_obj <- venn.diagram(
  x = subset,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 1.1, cat.fontface = "bold"
)

grid.newpage()
png("images/overlap_bottom_NA_5_NILs.png", width = 2000, height = 1500, res = 300)
grid.draw(venn_obj)
dev.off()
```

![](images/overlap_bottom_NA_5_NILs.png)

``` r
subset <- list_bottom_DMP_geneID[3:6]

venn_obj <- venn.diagram(
  x = subset,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 1.1, cat.fontface = "bold"
)

grid.newpage()
png("images/overlap_bottom_NA_4_NILs.png", width = 2000, height = 1500, res = 300)
grid.draw(venn_obj)
dev.off()


grid.newpage()
pdf("images/overlap_bottom_NA_4_NILs.pdf", width = 7, height = 5)
grid.draw(venn_obj)
dev.off()
```

![](images/overlap_bottom_NA_4_NILs.png)

``` r
subset <- list(list_bottom_DMP_geneID[[1]], unique(unlist(list_bottom_DMP_geneID[2:6])))

names(subset) <- c("B73xMo17","NIL_crosses")


venn_obj <- venn.diagram(
  x = subset,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 1.1, cat.fontface = "bold"
)
grid.newpage()
grid.draw(venn_obj)
```

``` r
gs=39091

overlap <-  newGeneOverlap(subset$NIL_crosses,subset$B73xMo17 , genome.size = gs)
print(testGeneOverlap(overlap))
```

    Detailed information about this GeneOverlap object:
    listA size=2283, e.g. Zm00001eb415160 Zm00001eb049630 Zm00001eb435100
    listB size=569, e.g. Zm00001eb265850 Zm00001eb060190 Zm00001eb131840
    Intersection size=285, e.g. Zm00001eb124790 Zm00001eb060890 Zm00001eb345670
    Union size=2567, e.g. Zm00001eb415160 Zm00001eb049630 Zm00001eb435100
    Genome size=39091
    # Contingency Table:
          notA  inA
    notB 36524 1998
    inB    284  285
    Overlapping p-value=1.4e-196
    Odds ratio=18.3
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.1

#### Overlap 27 genes with introgressed genes

Are these 27 genes introgressed

``` r
list_top_DMP <- readRDS("data/rnaseq/list_top_DMP.Rds")

# Create a list of genes
list_top_DMP_geneID <- lapply(list_top_DMP, names)


list_introgressed_genes_all <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

list_introgressed_genes_all_unique <- unique(unlist(list_introgressed_genes_all))

overlap <- Reduce(intersect, list_bottom_DMP_geneID[3:6])

gs=39091

overlap_test <-  newGeneOverlap(list_introgressed_genes_all_unique, overlap, genome.size = gs)
print(testGeneOverlap(overlap_test))
```

    Detailed information about this GeneOverlap object:
    listA size=7376, e.g. Zm00001eb109780 Zm00001eb115650 Zm00001eb115660
    listB size=27, e.g. Zm00001eb397940 Zm00001eb337690 Zm00001eb265850
    Intersection size=9, e.g. Zm00001eb265850 Zm00001eb337690 Zm00001eb395330
    Union size=7394, e.g. Zm00001eb109780 Zm00001eb115650 Zm00001eb115660
    Genome size=39091
    # Contingency Table:
          notA  inA
    notB 31697 7367
    inB     18    9
    Overlapping p-value=0.054
    Odds ratio=2.2
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.0

Near significant overlap with 9/27 being introgressed.

Check where are these genes

``` r
gene_info <- read.delim("data/annotations/gene.clean.bed", header=FALSE)
names(gene_info) <- c("chr","start","end","geneID")


table(gene_info %>% filter(geneID %in% overlap) %>% pull(chr))
```

``` r
annotation <- gene_info %>% filter(geneID %in% overlap) %>% dplyr::select(geneID,chr,start,end)

chr <- rep(paste0("chr", 1:10), 1)

start <- rep("1",10)

end <- c("308452471", "243675191", "238017767", "250330460", "226353449",
"181357234", "185808916", "182411202", "163004744", "152435371")

centromere <- c("137652500","96730000","87245000","109920000",
"105270000","59037500","56967500","51440000","56332500","51735000")

chromoMap_file <- data.frame(chr, as.integer(start), as.integer(end), as.integer(centromere))

chromoMap(list(chromoMap_file),list(annotation))
```

#### GO 27 genes overlap

``` r
overlap <- Reduce(intersect, list_bottom_DMP_geneID[3:6])

writeLines(overlap)
```

Zm00001eb397940 Zm00001eb337690 Zm00001eb265850 Zm00001eb418610
Zm00001eb124940 Zm00001eb034050 Zm00001eb056980 Zm00001eb383370
Zm00001eb286760 Zm00001eb121900 Zm00001eb044860 Zm00001eb261920
Zm00001eb406490 Zm00001eb395330 Zm00001eb124950 Zm00001eb002680
Zm00001eb225360 Zm00001eb257130 Zm00001eb437130 Zm00001eb293780
Zm00001eb400020 Zm00001eb209990 Zm00001eb368000 Zm00001eb376590
Zm00001eb148420 Zm00001eb169600 Zm00001eb138370

``` r
overlap <- Reduce(intersect, list_bottom_DMP_geneID[3:6])

lp <- perform_GO(overlap)

ggsave(
  "images/GO_BP_DMP_bottom_quantiles_plots.png",
  lp[[1]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_MF_DMP_bottom_quantiles_plots.png",
  lp[[2]],
  width = 8,
  height = 5,
  dpi = 150
)

ggsave(
  "images/GO_CC_DMP_bottom_quantiles_plots.png",
  lp[[3]],
  width = 8,
  height = 5,
  dpi = 150
)
```

![](images/GO_BP_DMP_bottom_quantiles_plots.png)
![](images/GO_MF_DMP_bottom_quantiles_plots.png)
![](images/GO_CC_DMP_bottom_quantiles_plots.png)

``` r
list_introgressed_genes <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

list_introgressed_genes_overlap <- Reduce(intersect, list_introgressed_genes)
```

``` r
dmp_list

list_to_df <- function(x, name){
  df1 <- as.data.frame(x)
  df1 <- df1 %>% rownames_to_column("geneID")
  colnames(df1) <- c("geneID","DMP")
  df1$genotype <- names(x)
  df1$genotype <- as.factor(df1$genotype)
  df1$geneID <- as.factor(df1$geneID)
  return(df1)
}

list_dmp_modified <- lapply(dmp_list, list_to_df)
```

### Overlap with introgressed genes

#### Top NA genes

``` r
list_introgressed_genes_all <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

list_introgressed_genes_all_unique <- unique(unlist(list_introgressed_genes_all))

list_top_DMP <- readRDS("data/rnaseq/list_top_DMP.Rds")
list_top_DMP_geneID <- lapply(list_top_DMP, names)
list_top_DMP_merged <- unique(unlist(list_top_DMP_geneID))

gs=39091

overlap <-  newGeneOverlap(list_introgressed_genes_all_unique,list_top_DMP_merged , genome.size = gs)
print(testGeneOverlap(overlap))
```

    Detailed information about this GeneOverlap object:
    listA size=7376, e.g. Zm00001eb109780 Zm00001eb115650 Zm00001eb115660
    listB size=2385, e.g. Zm00001eb293690 Zm00001eb256060 Zm00001eb256100
    Intersection size=423, e.g. Zm00001eb115840 Zm00001eb115970 Zm00001eb116010
    Union size=9338, e.g. Zm00001eb109780 Zm00001eb115650 Zm00001eb115660
    Genome size=39091
    # Contingency Table:
          notA  inA
    notB 29753 6953
    inB   1962  423
    Overlapping p-value=0.93
    Odds ratio=0.9
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.0

#### Bottom NA genes

``` r
list_introgressed_genes_all <- readRDS("data/introgression_call/list_introgressed_genes.Rds")

list_introgressed_genes_all_unique <- unique(unlist(list_introgressed_genes_all))

list_bottom_DMP <- readRDS("data/rnaseq/list_bottom_DMP.Rds")
list_bottom_DMP_geneID <- lapply(list_bottom_DMP, names)
list_bottom_DMP_merged <- unique(unlist(list_bottom_DMP_geneID))

gs=39091

overlap <-  newGeneOverlap(list_introgressed_genes_all_unique,list_bottom_DMP_merged , genome.size = gs)
print(testGeneOverlap(overlap))
```

    Detailed information about this GeneOverlap object:
    listA size=7376, e.g. Zm00001eb109780 Zm00001eb115650 Zm00001eb115660
    listB size=2567, e.g. Zm00001eb265850 Zm00001eb060190 Zm00001eb131840
    Intersection size=462, e.g. Zm00001eb115740 Zm00001eb116200 Zm00001eb116230
    Union size=9481, e.g. Zm00001eb109780 Zm00001eb115650 Zm00001eb115660
    Genome size=39091
    # Contingency Table:
          notA  inA
    notB 29610 6914
    inB   2105  462
    Overlapping p-value=0.88
    Odds ratio=0.9
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.0

### Overlap with cleavage sites

#### With top NA genes

``` r
list_files <- c("results_rRF_21nt_B73.txt",
                "results_rRF_21nt_Mo17.txt",
                "results_rRF_21nt_B73xMo17.txt",
                "results_rRF_21nt_b131.txt",
                "results_rRF_21nt_b131xB73.txt")

list_cleaveland <- list()

for (i in 1:length(list_files)){
  list_cleaveland[[list_files[[i]]]] <- format_cleaveland_output(paste("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/",list_files[[i]],sep=""))
}

names(list_cleaveland) <- c("B73","Mo17","B73xMo17","b131","b131xB73")

list_geneID <- lapply(list_cleaveland, function(x) unique(x$geneID))

list_geneID_merged <- unique(unlist(list_geneID))
# 114

list_top_DMP <- readRDS("data/rnaseq/list_top_DMP.Rds")
list_top_DMP_geneID <- lapply(list_top_DMP, names)
list_top_DMP_merged <- unique(unlist(list_top_DMP_geneID))

gs=39091

overlap <-  newGeneOverlap(list_geneID_merged,list_top_DMP_merged , genome.size = gs)
print(testGeneOverlap(overlap))
```

    Detailed information about this GeneOverlap object:
    listA size=114, e.g. Zm00001eb002740 Zm00001eb011980 Zm00001eb012340
    listB size=2385, e.g. Zm00001eb293690 Zm00001eb256060 Zm00001eb256100
    Intersection size=8, e.g. Zm00001eb283300 Zm00001eb195550 Zm00001eb251390
    Union size=2491, e.g. Zm00001eb002740 Zm00001eb011980 Zm00001eb012340
    Genome size=39091
    # Contingency Table:
          notA inA
    notB 36600 106
    inB   2377   8
    Overlapping p-value=0.39
    Odds ratio=1.2
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.0

8 genes out of 2377 are found to be cleaved by rRF based on degradome
data.

``` r
writeLines(overlap@intersection)
```

Zm00001eb283300 Zm00001eb195550 Zm00001eb251390 Zm00001eb258310
Zm00001eb348860 Zm00001eb243190 Zm00001eb091570 Zm00001eb371590

``` bash

cd /p/git_repositories/NOR_NIL_heterosis/data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped

$ while read i; do file=$(find . -type f -name "*${i}*"); cp $file selection_plots/; done < list_target.txt
```

Promising peaks for: Zm00001eb243190 (pub59 - plant U-box type E3
ubiquitin ligase59) Zm00001eb195550 (pco085810)

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

txi <- readRDS("data/rnaseq/txi.rds")

# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)

list_plots <- list()

for (i in 1:length(overlap@intersection)){
  list_plots[[i]] <- plot_gene(overlap@intersection[i])
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 4)

ggsave(
  "images/expression_8_NA_overlapping_genes_cleavage.png",
  combined,
  width = 15,
  height = 24,
  dpi = 300
)
```

![](images/expression_8_NA_overlapping_genes_cleavage.png)

#### With bottom NA genes

``` r
list_bottom_DMP <- readRDS("data/rnaseq/list_bottom_DMP.Rds")
list_bottom_DMP_geneID <- lapply(list_bottom_DMP, names)
list_bottom_DMP_merged <- unique(unlist(list_bottom_DMP_geneID))

gs=39091

overlap <-  newGeneOverlap(list_geneID_merged,list_bottom_DMP_merged , genome.size = gs)
print(testGeneOverlap(overlap))
```

    Detailed information about this GeneOverlap object:
    listA size=114, e.g. Zm00001eb002740 Zm00001eb011980 Zm00001eb012340
    listB size=2567, e.g. Zm00001eb265850 Zm00001eb060190 Zm00001eb131840
    Intersection size=14, e.g. Zm00001eb002740 Zm00001eb023680 Zm00001eb106990
    Union size=2667, e.g. Zm00001eb002740 Zm00001eb011980 Zm00001eb012340
    Genome size=39091
    # Contingency Table:
          notA inA
    notB 36424 100
    inB   2553  14
    Overlapping p-value=0.017
    Odds ratio=2.0
    Overlap tested using Fisher's exact test (alternative=greater)
    Jaccard Index=0.0

Significant intersect of 14 out of 2553.

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

txi <- readRDS("data/rnaseq/txi.rds")

# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)

list_plots <- list()

for (i in 1:length(overlap@intersection)){
  list_plots[[i]] <- plot_gene(overlap@intersection[i])
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 7)

ggsave(
  "images/expression_14_NA_overlapping_genes_cleavage.png",
  combined,
  width = 15,
  height = 24,
  dpi = 300
)
```

![](images/expression_14_NA_overlapping_genes_cleavage.png)

# 

1.  

# TraPR

# Data

TraPR sRNA-seq libraries were made with the NEBNext small RNA kit (cat.
No. E7300, NEB) to allow isolating sRNAs loaded in the RISC, so
potentially more likely to be biologically involved in TGS or PTGS.

![](images/library_structure_sRNAseq.png)

In
`/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F24A910000280_LIBdyjmR_sRNA_maize`

``` bash

# Copy fastq files
/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F24A910000280_LIBdyjmR_sRNA_maize

cat list_samples.txt
B73_TraPR
B73xMo17_TraPR
B73xb015_TraPR
B73xb172_TraPR
Mo17_TraPR
b015_TraPR
b131_TraPR
b131xB73_TraPR
b172_TraPR
b172xB73_TraPR
m047_TraPR
m047xMo17_TraPR

while read i; do
cp /mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F24A910000280_LIBdyjmR_sRNA_maize/${i}/${i}_L1_1.fq.gz raw_fastq
done < list_samples.txt

# Rename to remove useless suffix
cd raw_fastq
rename "_TraPR_L1_1" "" *gz
```

# Trimming

``` bash

# List raw fastq locations
find raw_fastq -name "*gz" > list_fastq.txt


#!/bin/bash
#
#SBATCH --job-name=trimming_cutadapt
#SBATCH --nodes=1
#SBATCH --ntasks=6
#SBATCH --mem=16000
#SBATCH --output=slurm/trimming.%A.%a.out
#SBATCH --error=slurm/trimming.%A.%a.err
#SBATCH --partition=medium
#SBATCH --time=01:00:00
#SBATCH --array=1-12

module load apptainer/1.3.4

app_shortcut="apptainer run --bind /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data /sw/container/bioinformatics/cutadapt-5.0.sif"

input_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p list_fastq.txt)
name_fastq=$(basename "$input_file" | cut -d. -f1)

$app_shortcut cutadapt -j 0 -a agatcggaagagcacacgtct --discard-untrimmed $input_file | $app_shortcut cutadapt -j 0 -m 18 -o trimmed_fastq/${name_fastq}.trimmed.fq.gz -
```

# Mapping

``` bash

#!/bin/bash
#SBATCH --job-name=bowtie2
#SBATCH --output=slurm/job-%x-%j.out
#SBATCH --error=slurm/job-%x-%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --partition=medium
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-12

module load gcc/14.2.0 samtools/1.21 bowtie/1.3.1

\ls -1 *gz > list_files.txt

mkdir -p mapped/fasta/collapsed/formated

index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/bowtie_index/index_Zm_B73_NAM5"

fastq_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p list_files.txt)

if [ ! -e "mapped/${fastq_file%%.*}.bam" ]; then
  bowtie -S -l 37 -n 1 -x $index --threads 8 -q $fastq_file | \
    samtools sort | samtools view -F 4 -b -o mapped/${fastq_file%%.*}.bam -
    
  # Convert to fasta
  samtools fasta -F 4 mapped/${fastq_file%%.*}.bam > mapped/fasta/${fastq_file%%.*}.fa
else
  echo "mapped/${fastq_file%%.*}.bam already exists"
fi
```

# Format data

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data/trimmed_fastq/mapped/fasta

# Collapse fasta files
for i in *fa; do
  srun -p scc-cpu --time=00:20:00 ~/bin/fastx_toolkit/fastx_collapser -i $i -o collapsed/${i%%.*}.fa &
done

cd collapsed

seqkit stats *fa

file          format  type   num_seqs     sum_len  min_len  avg_len  max_len
B73.fa        FASTA   DNA      28,301     657,111       18     23.2       47
B73xMo17.fa   FASTA   DNA      22,162     509,254       18       23       47
B73xb015.fa   FASTA   DNA   1,493,290  33,544,543       18     22.5       47
B73xb172.fa   FASTA   DNA   1,208,419  27,363,978       18     22.6       47
Mo17.fa       FASTA   DNA   1,631,880  37,122,865       18     22.7       47
b015.fa       FASTA   DNA   1,381,893  31,097,480       18     22.5       47
b131.fa       FASTA   DNA   1,654,529  37,915,325       18     22.9       47
b131xB73.fa   FASTA   DNA   1,257,683  28,706,526       18     22.8       47
b172.fa       FASTA   DNA   1,948,001  44,395,291       18     22.8       47
b172xB73.fa   FASTA   DNA   1,127,045  25,556,880       18     22.7       47
m047.fa       FASTA   DNA   1,384,406  31,220,097       18     22.6       47
m047xMo17.fa  FASTA   DNA   1,610,528  36,199,676       18     22.5       47


# Format and sort data by sequence name
for i in *.fa; do
  prefix=$(basename ${i%%.*})
  awk -v RS='\n>' -v ORS='\n>' -v OFS='' -F'\n' '{$1=$1 "\t"}1' $i | \
          awk 'BEGIN {FS = "-"}{print $2}' | awk '{print $2"\t"$1}' | \
          sed '$ d' | sort -k1,1  > formated/${prefix}.txt
done
```

Very low read number in two libraries (B73 and B73xMo17).

# Merge data

``` bash
# Convert underscore in hyphens so the suffix stay in the header
rename "_" "-" *txt

# specific the absolute path (. for current directory creates a bug). 
# Don't forget the final slash

# Load java
module load openjdk/17.0.11_9

directory="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data/trimmed_fastq/mapped/fasta/collapsed/formated/"

java -jar /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/scripts/GenerateDatasetJoinShellScript/dist/GenerateDatasetJoinShellScript.jar \
    -fileEnding txt -directory $directory

# Remove txt suffix that are added in header of the file
sed -i 's/\.txt//g' header.csv

srun -p scc-cpu --time=01:00:00 bash merge_datasets.sh &

# I need to remove the name of the first column (sequence)
sed -i 's/sequence//' header.csv


wc -l merged_dataset.csv
9926211 merged_dataset.csv
# 10M sequences

# Add header
cat header.csv merged_dataset.csv > cts_with_header.txt

unix2dos cts_with_header.txt

cut -d' ' -f1 merged_dataset.csv > sequences_trapr.txt
```

# PCA expression

``` r
# Import the cts matrix (not gene name is now the row name => required)
cts <- read.table("data/trapr/cts_with_header.txt", header=TRUE, row.names=1, check.names = FALSE)

# Create a more compact R object
saveRDS(cts,"data/trapr/cts.Rds")

cts <- readRDS("data/trapr/cts.Rds")

# Upload the coldata file
coldata <- data.frame(
  sample = c("B73", "B73xMo17", "B73xb015", "B73xb172", "Mo17", "b015", "b131", "b131xB73", "b172", "b172xB73", "m047", "m047xMo17"),
  NOR = c("homozygous", "heterozygous", "heterozygous", "heterozygous", "homozygous", "homozygous", "homozygous", "heterozygous", "homozygous", "heterozygous", "homozygous", "heterozygous")
, stringsAsFactors = FALSE)


# Convert the variables into factors
coldata[,names(coldata)] <- lapply(coldata[,names(coldata)] , factor)

saveRDS(coldata,"data/trapr/coldata.Rds")

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)
```

``` r
# Create a DESeqDataSet object
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design= ~sample)

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))


p <- ggplot(pcaData, aes(PC1, PC2, color=NOR, label=sample)) +  
  xlab(paste0("PC1: ",percentVar[1],"% variance")) + 
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +  
  theme_bw() +  
  ggtitle("PCA sRNA expression") + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5))

p + geom_text(size = 3)
```

![](images/PCA_traPR.png) B73 and B73xMo17 cluster apart from the rest
most likely because of their low sequencing depth.

# Reads per million analysis

Normalize raw read count into reads per million to compare samples with
each other.

``` r
# Import the cts matrix (not gene name is now the row name => required)
cts <- readRDS("data/trapr/cts.Rds")

# Upload the coldata file
coldata <- readRDS("data/trapr/coldata.Rds")

# Convert the variables into factors
col_names <- names(coldata)
coldata[,col_names] <- lapply(coldata[,col_names] , factor)

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)
```

``` r
m_cts <- as.matrix(cts)

# RPM normalize by dividing each value by the sum of the column and multiply by 1e6
rpm <- sweep(m_cts, 2, colSums(m_cts),`/`)
rpm <- rpm * 1e6

# Check, every column should sum to 1e6
colSums(rpm)
# 1e6

# Turn into dataframe
df_RPM <- as.data.frame(rpm)

# Put seq as variable and add size variable
df_RPM <- df_RPM %>% rownames_to_column(var="sequence")
df_RPM$size <- nchar(df_RPM$sequence)

# Set size and sequence as factor
df_RPM$size <- as.factor(df_RPM$size)
df_RPM$sequence <- as.factor(df_RPM$sequence)

df_RPM <- df_RPM %>% relocate(size, .after=sequence)

saveRDS(df_RPM, "data/trapr/df_RPM.Rds")

# Turn into a long list

df_RPM <- readRDS("data/trapr/df_RPM.Rds")

# Move to long list
df_RPM_long <- df_RPM %>% gather(sample, RPM, B73:m047xMo17)

# sample as factor
df_RPM_long$sample <- as.factor(df_RPM_long$sample)

# Save object
saveRDS(df_RPM_long, "data/trapr/df_RPM_long.Rds")
```

### sRNA expression overview

``` r
df_RPM_long <- readRDS("data/trapr/df_RPM_long.Rds")

long_df_rpm_size <- df_RPM_long %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

colnames(long_df_rpm_size) <- c("size", "genotype", "RPM", "nb_sequence")

long_df_rpm_size <- reorder_samples(long_df_rpm_size)

ggplot(long_df_rpm_size, aes(x = size, y = RPM, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/RPM_per_size_trapr.png) Show only from 20 to 30-nt

``` r
long_df_rpm_size %>%
  filter(size %in% rep(20:30)) %>%
  ggplot(aes(x = size, y = RPM, fill = genotype)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/RPM_per_size_trapr_20_30nt.png)

### Sequence diversity

``` r
df_RPM_long <- readRDS("data/trapr/df_RPM_long.Rds")

df_RPM_long_sum <- df_RPM_long %>% filter(RPM>0) %>% filter(size %in% rep(20:30)) %>% group_by(size, sample) %>% summarize(n_sum=n_distinct(sequence), .groups='drop')

colnames(df_RPM_long_sum) <- c("size", "genotype", "n_sum")

df_RPM_long_sum <- reorder_samples(df_RPM_long_sum)

df_RPM_long_sum %>% 
  ggplot(aes(x = size, y = n_sum, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  theme_bw() +
  ggtitle("sRNA sequence diversity") +
  ylab("Number of sRNAs") +
  xlab("Size in nt") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/sequence_diversity_TraPR.png)

## UNITAS analysis all sRNAs

Run UNITAS on all 4M sRNAs found across libraries

### Install software

Install UNITAS v1.9.1 from GitHub (<https://github.com/d-gebert/unitas>)

``` bash
chmod +x unitas_1.9.1.pl

cpan install Archive::Extract Getopt::Long File::Path LWP::Simple

# LWP::Protocol::https already installed 
perldoc -l LWP::Protocol::https

# Get maize database
perl unitas_1.9.1.pl -refdump -species Zea_mays
```

### Get TE annotation

Get the TE annotation from B73 NAM5:

``` bash

# Integrate TE annotation in UNITAS output

# Download B73 NAM5 TE annotation
wget https://raw.githubusercontent.com/oushujun/MTEC/master/maizeTE02052020
# Note: This version was now put in the "history" folder. A new version is available (maizeTE04092026)
# with 40 new TEs annotated

# I just need to add the prefix "TE|" so that Unitas 
# classifies the mapped sRNAs in the TE category
seqkit replace -p ^ -r "TE|" maizeTE02052020.fa > maizeTE02052020_renamed.fa
```

### Run Unitas

``` r
sequences_trapr <- read.table("data/trapr/sequences_trapr.txt", quote="\"", comment.char="")

# Keep only 20-30-nt
sequences_trapr$length <- nchar(sequences_trapr$V1)

sequences_trapr_20_30nt <- sequences_trapr %>% filter(length %in% c("20","21","22","23","24","25","26","27","28","29","30"))

make_fasta(sequences_trapr_20_30nt$V1, "data/trapr/sequences_trapr_20_30nt.fa")
```

``` bash
# Run Unitas
perl unitas_1.9.1.pl -input sequences_trapr_20_30nt \
    -refseq maizeTE02052020_renamed.fa -species Zea_mays
    
```

#### R import

``` r
df_RPM_long <- readRDS("data/trapr/df_RPM_long.Rds")

# Fasta output of UNITAS
df_rRFs <- fasta_to_df("data/trapr/unitas/fasta/unitas.rRNA.fas")
df_PC_genes <- fasta_to_df("data/trapr/unitas/fasta/unitas.protein_coding.fas")
df_TEs_unitas <- fasta_to_df("data/trapr/unitas/fasta/unitas.TE.fas")
df_tRFs_unitas <- fasta_to_df("data/trapr/unitas/fasta/unitas.tRNA.fas")

df_RPM_long_unitas <- df_RPM_long %>%
  mutate(category = ifelse((sequence %in% df_tRFs_unitas$sequence),
    "tRNA", ifelse((sequence %in% df_rRFs$sequence), "rRNA",
      ifelse((sequence %in% df_PC_genes$sequence), "PC_genes",
        ifelse((sequence %in% df_TEs_unitas$sequence), "TEs", "others")
      )
    )
  ))

df_RPM_long_unitas$category <- as.factor(df_RPM_long_unitas$category)

saveRDS(df_RPM_long_unitas, "data/trapr/df_RPM_long_unitas.Rds")
```

#### Sequence diversity per category

``` r
df_RPM_long_unitas <- readRDS("data/trapr/df_RPM_long_unitas.Rds")

df_RPM_long_unitas_sum <- df_RPM_long_unitas %>% filter(RPM>0) %>% group_by(category, sample) %>% summarize(n_sum=n_distinct(sequence), .groups='drop')

# Order categories
df_RPM_long_unitas_sum$category <- 
  factor(df_RPM_long_unitas_sum$category, levels = c("rRNA", "tRNA", "PC_genes", "TEs", "others"))

names(df_RPM_long_unitas_sum)[names(df_RPM_long_unitas_sum) == "sample"] <- "genotype"

df_RPM_long_unitas_sum <- reorder_samples(df_RPM_long_unitas_sum)

col <-c("#7b3294","#c2a5cf","#a6dba0","#008837","gray")

ggplot(df_RPM_long_unitas_sum, aes(x = genotype, y=n_sum, fill=category)) + 
  geom_bar(stat = "identity") +
  theme_bw() + 
  scale_fill_manual(values=col) +
  ylab("Number of sRNAs") + 
  xlab("") + 
  ggtitle("sRNA sequence diversity") + 
  theme(plot.title = element_text(hjust = 0.5))  + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  scale_y_continuous(labels = scales::comma_format()) +
      theme(axis.text.x = element_text(angle=45, hjust=1))
```

![](images/trapr_sRNA_sequence_diversity_stack.png)

#### Expression per category

``` r
df_RPM_long_unitas_sum <- df_RPM_long_unitas %>% group_by(category, sample) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df_RPM_long_unitas_mean  <- df_RPM_long_unitas_sum %>% group_by(category, sample) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')

# Order categories
df_RPM_long_unitas_mean$category <-
  factor(df_RPM_long_unitas_mean$category, levels = c("rRNA", "tRNA", "PC_genes", "TEs", "others"))

names(df_RPM_long_unitas_mean)[names(df_RPM_long_unitas_mean) == "sample"] <- "genotype"

df_RPM_long_unitas_mean <- reorder_samples(df_RPM_long_unitas_mean)

col <-c("#7b3294","#c2a5cf","#a6dba0","#008837","gray")

ggplot(df_RPM_long_unitas_mean, aes(x = genotype, y=RPM_mean, fill=category)) + 
  geom_bar(stat = "identity") +
  theme_bw() + 
  scale_fill_manual(values=col) +
  ylab("Reads per million") + 
  xlab("") + 
  ggtitle("sRNA expression levels") + 
  theme(plot.title = element_text(hjust = 0.5))  + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  scale_y_continuous(labels = scales::comma_format()) +
      theme(axis.text.x = element_text(angle=45, hjust=1))
```

![](images/RPM_per_type_trapr_sRNA.png)

## Size profile of rRFs

``` r
df_RPM_long_unitas <- readRDS("data/trapr/df_RPM_long_unitas.Rds")

df_RPM_long_unitas_sub <-  df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(!sample %in% c("B73","B73xMo17"))

df_RPM_long_sum <- df_RPM_long_unitas_sub %>% filter(RPM>0) %>% filter(size %in% rep(20:30)) %>% group_by(size, sample) %>% summarize(n_sum=n_distinct(sequence), .groups='drop')

colnames(df_RPM_long_sum) <- c("size", "genotype", "n_sum")

df_RPM_long_sum <- reorder_samples(df_RPM_long_sum)

df_RPM_long_sum %>% 
  ggplot(aes(x = size, y = n_sum, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  theme_bw() +
  ggtitle("rRFs sequence diversity") +
  ylab("Number of sRNAs") +
  xlab("Size in nt") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/rRF_TraPR_sequence_diversity.png)

### rRF expression overview

``` r
df_RPM_long_unitas <- readRDS("data/trapr/df_RPM_long_unitas.Rds")

df_RPM_long_unitas_sub <-  df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(!sample %in% c("B73","B73xMo17"))

long_df_rpm_size <- df_RPM_long_unitas_sub %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

colnames(long_df_rpm_size) <- c("size", "genotype", "RPM", "nb_sequence")

long_df_rpm_size <- reorder_samples(long_df_rpm_size)

ggplot(long_df_rpm_size, aes(x = size, y = RPM, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/rRF_TraPR_expression.png)

## Map to 35S allele T

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data/trimmed_fastq

mkdir mapped_35S_allele_T

\ls *gz > list_fastq.txt

#!/bin/bash
#
#SBATCH --job-name=bowtie_mapping
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=16000
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=00:30:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-12

module load gcc bowtie samtools

input_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p list_fastq.txt)
name=$(echo "$input_file" | xargs basename | cut -d. -f1)

index="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_35S_T_allele/seq_35S_B73_T_allele"

bowtie -p 8 -S -x $index \
-q $input_file | \
samtools view -F 4 -b |  samtools sort -o mapped_35S_allele_T/${name}.bam - 

samtools index mapped_35S_allele_T/${name}.bam
```

``` bash

for i in *bam; do
  count=$(samtools view -c -F 260 $i)
  echo -e "${i%%.*}\t$count"
done > summary_mapping.txt

B73     4374
B73xMo17        2302
B73xb015        110809
B73xb172        75841
Mo17    97791
b015    77658
b131    135784
b131xB73        66601
b172    100271
b172xB73        60128
m047    129112
m047xMo17       101022

# Get the fasta back
mkdir fasta

for i in *bam; do
samtools fasta $i > fasta/${i%%.*}.fasta;
done

cat *fasta > concatenated.fa

seqkit stats concatenated.fa
file             format  type  num_seqs     sum_len  min_len  avg_len  max_len
concatenated.fa  FASTA   DNA    961,693  21,729,289       18     22.6       47


# Collapse
~/bin/fastx_toolkit/fastx_collapser -i concatenated.fa -o concatenated.collapsed.fa

seqkit stats concatenated.collapsed.fa
file                       format  type  num_seqs    sum_len  min_len  avg_len  max_len
concatenated.collapsed.fa  FASTA   DNA    133,521  3,317,442       18     24.8       47


grep N concatenated.collapsed.fa | wc -l
2516
```

2516 sequences contain at least one N, most of the time at the 5’ end

Go back to BAM file

``` bash

samtools view Mo17.bam | cut -f10 | grep "N" | wc -l
380

samtools view Mo17.bam | grep -w NTGTAAGTGGCAGAGTGGT

V350285623L3C003R07200863388:0:0:0:0    0       rDNA_35S_allele_T       5725    255     19M     *       0       0       NTGTAAGTGGCAGAGTGGT     !EEEEEEEEEEEEEEEEEE   XA:i:2  MD:Z:0T17C0     NM:i:2  XM:i:1

# Back to fastq file
zgrep -A1 V350285623L3C003R07200863388 Mo17.trimmed.fq.gz
@V350285623L3C003R07200863388:0:0:0:0 1:N:0:TGACAT
NTGTAAGTGGCAGAGTGGT
```

The Ns are within the fastq files. I did not set `--max-n 0` during the
trimming. That is why I get some reads with Ns.

``` bash

seqkit stats *gz -o summary_fastq.txt

cat summary_fastq.txt | tr -s " " | cut -d' ' -f1,4
file num_seqs
B73.trimmed.fq.gz 47,050
B73xMo17.trimmed.fq.gz 81,499
B73xb015.trimmed.fq.gz 4,735,844
B73xb172.trimmed.fq.gz 2,985,192
Mo17.trimmed.fq.gz 5,361,002
b015.trimmed.fq.gz 3,711,918
b131.trimmed.fq.gz 4,609,408
b131xB73.trimmed.fq.gz 3,095,953
b172.trimmed.fq.gz 5,662,646
b172xB73.trimmed.fq.gz 2,731,982
m047.trimmed.fq.gz 4,727,316
m047xMo17.trimmed.fq.gz 5,654,716
```

One sequence shows a peak not present in the sRNA-seq data =\>
AGTCAGAATCCAAGCTAGCA

1.  # 

# sRNA-seq analysis

## Data

sRNA-seq libraries were made with the NEBNext small RNA kit (cat.
No. E7300, NEB).

![](images/library_structure_sRNAseq.png)

Samples were sequenced in three lanes, first replicate in one lane, and
second and third in two other lanes.

``` bash

# First lane (rep 2) SE50 BGISEQ-500
/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBfbksR_mRNA_sRNA_degradome_johan_doga/F22FTSEUHT1495_LIBfbksR_SE50_3lane/data_sRNA_NOR_NILs/raw_fastq/

# Second lane (rep 1 and 3) PE50 DNBSEQ-G400
/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F24A910000280_LIBzmbnR_sRNA_maize_arabidopsis/raw_reads

# third lane (rep 1 and 3) - SE50 DNBSEQ-G400
/mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F24A910000280_LIBdyjmR_sRNA_maize/
```

Gather all fastq file in one place

``` bash

# Create a workspace to store data
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq

while read i; do 
find /mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/ -type f -name $i -exec cp {} . \;
done < file_to_find

# Rename file for consistent names
while read i; do
mv $i
done < rename.txt

\ls -1 *gz
B73_rep1.fq.gz
B73_rep2.fq.gz
B73_rep3.fq.gz
B73xMo17_rep1.fq.gz
B73xMo17_rep2.fq.gz
B73xMo17_rep3.fq.gz
B73xb015_rep1.fq.gz
B73xb015_rep2.fq.gz
B73xb015_rep3.fq.gz
B73xb172_rep1.fq.gz
B73xb172_rep2.fq.gz
B73xb172_rep3.fq.gz
Mo17_rep1.fq.gz
Mo17_rep2.fq.gz
Mo17_rep3.fq.gz
b015_rep1.fq.gz
b015_rep2.fq.gz
b015_rep3.fq.gz
b131_rep1.fq.gz
b131_rep2.fq.gz
b131_rep3.fq.gz
b131xB73_rep1.fq.gz
b131xB73_rep2.fq.gz
b131xB73_rep3.fq.gz
b172_rep1.fq.gz
b172_rep2.fq.gz
b172_rep3.fq.gz
b172xB73_rep1.fq.gz
b172xB73_rep2.fq.gz
b172xB73_rep3.fq.gz
m047_rep1.fq.gz
m047_rep2.fq.gz
m047_rep3.fq.gz
m047xMo17_rep1.fq.gz
m047xMo17_rep2.fq.gz
m047xMo17_rep3.fq.gz
```

## Trimming

``` bash

#!/bin/bash
#
#SBATCH --job-name=trimming_cutadapt
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16000
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=04:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load apptainer/1.3.4

app_shortcut="apptainer run --bind /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq /sw/container/bioinformatics/cutadapt-5.0.sif"

adapter_sequence="AGATCGGAAGAGCACACGTCT"

input_path=$(find raw_fastq -type f -name "*.gz" | sed -n ${SLURM_ARRAY_TASK_ID}p)
input_file=$(basename $input_path)
name_fastq=$(echo "$input_file" | cut -d. -f1)

echo "Processing file $input_path"

if [ -e "trimmed_fastq/${name_fastq}.trimmed.fq.gz" ]; then
  echo "trimmed_fastq/${name_fastq}.trimmed.fq.gz already exists, skip $input_path"
else
  $app_shortcut cutadapt --discard-untrimmed --quality-base 33 -a $adapter_sequence -j 8 $input_path | $app_shortcut cutadapt -j 8 --max-n 0 -m 17 - -o trimmed_fastq/${name_fastq}.trimmed.fq.gz
fi
```

Summary trimmed reads

``` bash

for i in log/*out; do
  fastq=$(grep "Processing" $i | cut -d' ' -f3)
  total_reads=$(grep "Total reads processed:" $i | cut -d":" -f2)
  nb_reads_trimmed=$(grep "Reads written (passing filters)" $i | cut -d":" -f2 | cut -d"(" -f1)
  sample=$(basename $fastq)
  echo -e "$sample\t$total_reads$t$nb_reads_trimmed"
done > trimmed_reads/summary_trimming.txt
```

The maximum read length is 47, due to the trimming that considers a
minimum overlap of 3 nt with the adapter sequence (-O 3 by default) for
3’ trimming.

## Fastqc

``` bash

#!/bin/bash
#
#SBATCH --job-name=fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=10000
#SBATCH --output=log/fastqc.%A.%a.out
#SBATCH --error=log/fastqc.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=04:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load miniforge3

source activate bioinfo

input_path=$(find . -type f -name "*.fq.gz" | sed -n ${SLURM_ARRAY_TASK_ID}p)

fastqc $input_path -o fastqc_reports -t 8
```

``` bash

source activate bioinfo

multiqc .
```

## Allele-specific expression A/T 35S

### Mapping

Map to same 35S transcriptional unit than for the RNA-seq data

``` bash
# Get B73 NAM5 genome (chromosome and contigs)
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0.fa.gz
gunzip Zm-B73-REFERENCE-NAM-5.0.fa.gz

echo -e "chr6\t16802261\t16808035\t35SS\t.\t-" > seq_35S_B73_T_allele.bed

bedtools getfasta -s -fi /mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/Zm-B73-REFERENCE-NAM-5.0.fa -bed seq_35S_B73_T_allele.bed > seq_35S_B73_T_allele.fa

# Rename sequence rDNA_35S_allele_T
sed -i '1 s/.*/>rDNA_35S_allele_T/' seq_35S_B73_T_allele.fa

bowtie-build -f seq_35S_B73_T_allele.fa seq_35S_B73_T_allele

find /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/trimmed_fastq/ -name "*gz" > list_fastq.txt
```

Default mapping parameters used: 2 mismatches `-n 2` in a seed of length
28 `-l 28`.

``` bash

#!/bin/bash
#
#SBATCH --job-name=bowtie_mapping
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=16000
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=04:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load gcc bowtie samtools

input_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p list_fastq.txt)
name=$(echo "$input_file" | xargs basename | cut -d. -f1)

index="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_35S_T_allele/seq_35S_B73_T_allele"

bowtie -p 8 -S -x $index \
-q $input_file | \
samtools view -F 4 -b |  samtools sort -o mapped_reads/${name}.bam - 

samtools index mapped_reads/${name}.bam
```

``` bash
cd mapped_reads

for i in *bam; do 
  nb_reads=$(samtools flagstats $i | grep "in total" | cut -d' ' -f1)
  echo -e "$i\t$nb_reads"
done | sort -k2n

B73xMo17_rep3.bam       1396338
b131_rep1.bam   1526189
B73xb015_rep1.bam       1546247
B73xb172_rep1.bam       1610808
B73xb015_rep3.bam       1831809
B73_rep1.bam    1973273
b172xB73_rep3.bam       2003678
Mo17_rep1.bam   2089331
b172xB73_rep1.bam       2306460
b015_rep1.bam   2362707
b131xB73_rep3.bam       2620464
B73xb172_rep3.bam       2691653
B73xMo17_rep1.bam       2951828
B73xMo17_rep2.bam       2964786
m047xMo17_rep1.bam      3165074
b172_rep1.bam   3333895
m047_rep1.bam   3428840
m047xMo17_rep3.bam      3606923
b172_rep2.bam   3677739
B73_rep3.bam    3705771
m047_rep3.bam   3858071
Mo17_rep2.bam   3868315
Mo17_rep3.bam   4235795
b131xB73_rep1.bam       4581009
b131_rep3.bam   4584555
b172_rep3.bam   4645088
m047xMo17_rep2.bam      4862954
b015_rep3.bam   5268429
B73xb172_rep2.bam       5502889
b131xB73_rep2.bam       6497839
B73xb015_rep2.bam       7334206
b131_rep2.bam   9957111
b015_rep2.bam   11136831
B73_rep2.bam    11574283
b172xB73_rep2.bam       13558614
m047_rep2.bam   18713199
```

### A/T calling

``` bash

#!/bin/bash
#
#SBATCH --job-name=bowtie_mapping
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=01:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load bcftools

for i in mapped_reads/*bam; do
  call=$(bcftools mpileup \
      -d 0 \
      -f seq_35S_B73_T_allele.fa \
      -r rDNA_35S_allele_T:4223-4223 \
      -a FORMAT/DP,FORMAT/AD \
      $i \
      -Ou |
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%DP\t%AD]\n')
  name=$(basename "$i" | cut -d. -f1)
  echo -e "$name\t$call" >> call_pos_4223.txt
done
```

``` bash
B73_rep1        rDNA_35S_allele_T       4223    T       A,C,G   4116    3786,288,40,2
B73_rep2        rDNA_35S_allele_T       4223    T       A,C,G   36993   36229,479,247,38
B73_rep3        rDNA_35S_allele_T       4223    T       A,C,G   8462    8172,202,65,23
B73xMo17_rep1   rDNA_35S_allele_T       4223    T       A,C,G   5960    3807,2102,46,5
B73xMo17_rep2   rDNA_35S_allele_T       4223    T       A,C,G   6860    4520,2294,36,10
B73xMo17_rep3   rDNA_35S_allele_T       4223    T       A,C,G   2744    1720,1010,10,4
B73xb015_rep1   rDNA_35S_allele_T       4223    T       A,C,G   3713    2300,1372,28,13
B73xb015_rep2   rDNA_35S_allele_T       4223    T       A,C,G   17916   10866,6943,85,22
B73xb015_rep3   rDNA_35S_allele_T       4223    T       A,C,G   4875    3255,1568,43,9
B73xb172_rep1   rDNA_35S_allele_T       4223    T       A,C,G   2903    1712,1174,11,6
B73xb172_rep2   rDNA_35S_allele_T       4223    T       A,C,G   13324   7802,5443,66,13
B73xb172_rep3   rDNA_35S_allele_T       4223    T       A,C,G   6175    3587,2536,41,11
Mo17_rep1       rDNA_35S_allele_T       4223    T       A,G,C   2792    171,2608,8,5
Mo17_rep2       rDNA_35S_allele_T       4223    T       A,G,C   8088    167,7903,14,4
Mo17_rep3       rDNA_35S_allele_T       4223    T       A,G,C   8716    208,8479,21,8
b015_rep1       rDNA_35S_allele_T       4223    T       A,G,C   5261    31,5199,28,3
b015_rep2       rDNA_35S_allele_T       4223    T       A,G,C   18877   163,18669,36,9
b015_rep3       rDNA_35S_allele_T       4223    T       A,G,C   13229   54,13112,56,7
b131_rep1       rDNA_35S_allele_T       4223    T       A,G,C   2697    101,2586,8,2
b131_rep2       rDNA_35S_allele_T       4223    T       A,G,C   17238   261,16913,52,12
b131_rep3       rDNA_35S_allele_T       4223    T       A,G,C   8513    185,8297,24,7
b131xB73_rep1   rDNA_35S_allele_T       4223    T       A,G,C   7406    134,7244,23,5
b131xB73_rep2   rDNA_35S_allele_T       4223    T       A,C,G   12596   7666,4845,64,21
b131xB73_rep3   rDNA_35S_allele_T       4223    T       A,C,G   5330    2856,2427,37,10
b172_rep1       rDNA_35S_allele_T       4223    T       A,G,C   5744    353,5368,16,7
b172_rep2       rDNA_35S_allele_T       4223    T       A,G,C   6328    230,6075,17,6
b172_rep3       rDNA_35S_allele_T       4223    T       A,G,C   6987    199,6761,19,8
b172xB73_rep1   rDNA_35S_allele_T       4223    T       A,C,G   5287    3214,2021,34,18
b172xB73_rep2   rDNA_35S_allele_T       4223    T       A,C,G   29143   18815,10152,146,30
b172xB73_rep3   rDNA_35S_allele_T       4223    T       A,C,G   4615    3027,1539,41,8
m047_rep1       rDNA_35S_allele_T       4223    T       C,A,G   10154   9973,88,82,11
m047_rep2       rDNA_35S_allele_T       4223    T       A,C,G   43372   42604,505,250,13
m047_rep3       rDNA_35S_allele_T       4223    T       C,A,G   10929   10702,120,91,16
m047xMo17_rep1  rDNA_35S_allele_T       4223    T       A,C,G   7929    4883,2963,53,30
m047xMo17_rep2  rDNA_35S_allele_T       4223    T       A,C,G   11244   6885,4294,51,14
m047xMo17_rep3  rDNA_35S_allele_T       4223    T       A,C,G   9632    5968,3589,57,18
```

| sample         | DP    | T     | A     | %T    | %A    |
|----------------|-------|-------|-------|-------|-------|
| B73_rep1       | 4116  | 3786  | 288   | 92.9% | 7.1%  |
| B73_rep2       | 36993 | 36229 | 479   | 98.7% | 1.3%  |
| B73_rep3       | 8462  | 8172  | 202   | 97.6% | 2.4%  |
| B73xMo17_rep1  | 5960  | 3807  | 2102  | 64.4% | 35.6% |
| B73xMo17_rep2  | 6860  | 4520  | 2294  | 66.3% | 33.7% |
| B73xMo17_rep3  | 2744  | 1720  | 1010  | 63.0% | 37.0% |
| B73xb015_rep1  | 3713  | 2300  | 1372  | 62.6% | 37.4% |
| B73xb015_rep2  | 17916 | 10866 | 6943  | 61.0% | 39.0% |
| B73xb015_rep3  | 4875  | 3255  | 1568  | 67.5% | 32.5% |
| B73xb172_rep1  | 2903  | 1712  | 1174  | 59.3% | 40.7% |
| B73xb172_rep2  | 13324 | 7802  | 5443  | 58.9% | 41.1% |
| Mo17_rep1      | 2792  | 171   | 2608  | 6.2%  | 93.8% |
| Mo17_rep2      | 8088  | 167   | 7903  | 2.1%  | 97.9% |
| Mo17_rep3      | 8716  | 208   | 8479  | 2.4%  | 97.6% |
| b015_rep1      | 5261  | 31    | 5199  | 0.6%  | 99.4% |
| b015_rep2      | 18877 | 163   | 18669 | 0.9%  | 99.1% |
| b015_rep3      | 13229 | 54    | 13112 | 0.4%  | 99.6% |
| b131_rep1      | 2697  | 101   | 2586  | 3.8%  | 96.2% |
| b131_rep2      | 17238 | 261   | 16913 | 1.5%  | 98.5% |
| b131_rep3      | 8513  | 185   | 8297  | 2.2%  | 97.8% |
| b131xB73_rep1  | 7406  | 134   | 7244  | 1.8%  | 98.2% |
| b131xB73_rep2  | 12596 | 7666  | 4845  | 61.3% | 38.7% |
| b131xB73_rep3  | 5330  | 2856  | 2427  | 54.1% | 45.9% |
| b172_rep1      | 5744  | 353   | 5368  | 6.2%  | 93.8% |
| b172_rep2      | 6328  | 230   | 6075  | 3.6%  | 96.4% |
| b172_rep3      | 6987  | 199   | 6761  | 2.9%  | 97.1% |
| b172xB73_rep1  | 5287  | 3214  | 2021  | 61.4% | 38.6% |
| b172xB73_rep2  | 29143 | 18815 | 10152 | 65.0% | 35.0% |
| b172xB73_rep3  | 4615  | 3027  | 1539  | 66.3% | 33.7% |
| m047_rep1      | 10154 | 9973  | 88    | 99.1% | 0.9%  |
| m047_rep2      | 43372 | 42604 | 505   | 98.8% | 1.2%  |
| m047_rep3      | 10929 | 10702 | 120   | 98.9% | 1.1%  |
| m047xMo17_rep1 | 7929  | 4883  | 2963  | 62.2% | 37.8% |
| m047xMo17_rep2 | 11244 | 6885  | 4294  | 61.6% | 38.4% |
| m047xMo17_rep3 | 9632  | 5968  | 3589  | 62.4% | 37.6% |

On the contrary of the A/T SNP call with RNA-seq data, sRNA-seq data
show a non-additive expression pattern with a 60-40 T-A ratio, as if B73
copies are generating more sRNAs than Mo17 copies. b131xB73_rep1 shows a
98% A expression, suggesting that this sample is probably b131. Remove
this sample from further analysis.

### Call all variants

``` r
#!/bin/bash
#
#SBATCH --job-name=bowtie_mapping
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=10G
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=01:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load bcftools

for i in mapped_reads/*bam; do
  call=$(bcftools mpileup \
      -d 0 \
      -f seq_35S_B73_T_allele.fa \
      -a FORMAT/DP,FORMAT/AD \
      $i \
      -Ou |
  bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%DP\t%AD]\n')
  name=$(basename "$i" | cut -d. -f1)
  echo -e "$name\t$call" >> call_pos_all.txt
done
```

Check what type of SNPs are found

``` bash

cut -f3,4 call_pos_all.txt | cut -d, -f1 | sort | uniq -c | sort -r
  50680 C       T
  50058 G       A
  42141 A       G
  38511 T       C
   5072 G       T
   4756 G       C
   3682 G       <*>
   3527 A       T
   3510 C       <*>
   1619 A       <*>
    979 T       <*>
    968 C       A
    653 C       G
    644 A       C
    506 T       A
    348 T       G
     36 1       T
```

Mostly C\>T and G\>A. Looks like a bisulfite conversion pattern.

### Strand mapping bias

``` bash

# Exclude reverse mapped reads
for i in *bam; do 
  samtools view -c -F 16 $i  >> count_forward.txt
done

# Keep only reversed mapped reads
for i in *bam; do 
  samtools view -c -f 16 $i  >> count_reverse.txt
done
```

| sample | reads_mapped_35S | mapping_sense_35S | mapping_antisense_35S | percent_sense_35S |
|----|----|----|----|----|
| B73xMo17_rep1 | 2,951,828 | 2,949,123 | 2,705 | 99.91% |
| B73xMo17_rep2 | 2,964,786 | 2,963,326 | 1,460 | 99.95% |
| B73xMo17_rep3 | 1,396,338 | 1,394,695 | 1,643 | 99.88% |
| B73xb015_rep1 | 1,546,247 | 1,544,634 | 1,613 | 99.90% |
| B73xb015_rep2 | 7,334,206 | 7,331,254 | 2,952 | 99.96% |
| B73xb015_rep3 | 1,831,809 | 1,830,258 | 1,551 | 99.92% |
| B73xb172_rep1 | 1,610,808 | 1,608,602 | 2,206 | 99.86% |
| B73xb172_rep2 | 5,502,889 | 5,500,003 | 2,886 | 99.95% |
| B73xb172_rep3 | 2,691,653 | 2,688,833 | 2,820 | 99.90% |
| Mo17_rep1 | 2,089,331 | 2,087,916 | 1,415 | 99.93% |
| Mo17_rep2 | 3,868,315 | 3,866,105 | 2,210 | 99.94% |
| Mo17_rep3 | 4,235,795 | 4,233,856 | 1,939 | 99.95% |
| b015_rep1 | 2,362,707 | 2,362,074 | 633 | 99.97% |
| b015_rep2 | 11,136,831 | 11,134,821 | 2,010 | 99.98% |
| b015_rep3 | 5,268,429 | 5,266,369 | 2,060 | 99.96% |
| b131_rep1 | 1,526,189 | 1,525,398 | 791 | 99.95% |
| b131_rep2 | 9,957,111 | 9,953,595 | 3,516 | 99.96% |
| b131_rep3 | 4,584,555 | 4,582,820 | 1,735 | 99.96% |
| b131xB73_rep1 | 4,581,009 | 4,579,281 | 1,728 | 99.96% |
| b131xB73_rep2 | 6,497,839 | 6,494,409 | 3,430 | 99.95% |
| b131xB73_rep3 | 2,620,464 | 2,618,607 | 1,857 | 99.93% |
| b172_rep1 | 3,333,895 | 3,330,190 | 3,705 | 99.89% |
| b172_rep2 | 3,677,739 | 3,674,220 | 3,519 | 99.90% |
| b172_rep3 | 4,645,088 | 4,642,082 | 3,006 | 99.94% |
| b172xB73_rep1 | 2,306,460 | 2,303,695 | 2,765 | 99.88% |
| b172xB73_rep2 | 13,558,614 | 13,552,715 | 5,899 | 99.96% |
| b172xB73_rep3 | 2,003,678 | 2,001,400 | 2,278 | 99.89% |
| m047_rep1 | 3,428,840 | 3,424,324 | 4,516 | 99.87% |
| m047_rep2 | 18,713,199 | 18,708,970 | 4,229 | 99.98% |
| m047_rep3 | 3,858,071 | 3,855,749 | 2,322 | 99.94% |
| m047xMo17_rep1 | 3,165,074 | 3,161,699 | 3,375 | 99.89% |
| m047xMo17_rep2 | 4,862,954 | 4,861,001 | 1,953 | 99.96% |
| m047xMo17_rep3 | 3,606,923 | 3,604,536 | 2,387 | 99.93% |

\>99.8% of the reads map to the sense strand, suggesting sRNAs are
derived from rRNAs.

### Mapping with 3 mismatches allowed

``` bash

#!/bin/bash
#
#SBATCH --job-name=bowtie_mapping
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=16000
#SBATCH --output=log/slurm.%j.%A.%a.out
#SBATCH --error=log/slurm.%j.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=04:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load gcc bowtie samtools

input_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p list_fastq.txt)
name=$(echo "$input_file" | xargs basename | cut -d. -f1)


index="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_35S_T_allele/seq_35S_B73_T_allele"

bowtie -v 3 -p 8 -S -x $index \
-q $input_file | \
samtools view -F 4 -b |  samtools sort -o mapped_reads_v3/${name}.bam - 

samtools index mapped_reads_v3/${name}.bam
```

1.  

## Mapping to B73 genome

We mapped sRNAs to B73 NAM5 assembly (chromosomes and scaffolds). Fasta
file was obtained on
<https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0.fa.gz>

``` bash

# Get B73 NAM5 genome (chromosome and contigs)
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0.fa.gz
gunzip Zm-B73-REFERENCE-NAM-5.0.fa.gz

# Index genome
module load gcc/14.2.0 bowtie/1.3.1 samtools/1.21
srun -p scc-cpu --cpus-per-task=4 --mem=16G --time=02:00:00 bowtie-build \
  -f Zm-B73-REFERENCE-NAM-5.0.fa bowtie_index/index_Zm_B73_NAM5 
```

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/trimmed_fastq

mkdir -p mapped/fasta/collapsed/formated

\ls *fq.gz > list_files.txt

#!/bin/bash
#SBATCH --job-name=bowtie2
#SBATCH --output=slurm/job-%x-%j.out
#SBATCH --error=slurm/job-%x-%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --partition=scc-cpu
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-36

module load gcc/14.2.0 samtools/1.21 bowtie/1.3.1

index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/bowtie_index/index_Zm_B73_NAM5"

fastq_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p list_files.txt)

# Allow 1 mismatch
bowtie -S -v 1 -x $index --threads 8 -q $fastq_file | \
  samtools sort | samtools view -F 4 -b -o mapped/${fastq_file%%.*}.bam -

# Convert to fasta
samtools fasta -F 4 mapped/${fastq_file%%.*}.bam > mapped/fasta/${fastq_file%%.*}.fa
```

## Format data

To perform the PCA of sRNAs expression of the different samples, we
considered every sRNA sequence has a gene and looked at the read count
across all samples. We gathered these raw read count into a matrix that
can then be processed into DESeq2 as a standard gene read count matrix.

Use collapsed reads by `fastx_collapser` which gives the sequence and
the number of times it occurs in a given sample with the number of
occurrences within the fasta header.

Example:

    >1-460089
    TGCAAATCTAACGAAGTGCTCCTGGACG
    >2-206928
    CGTTATTTTACTTATTCCGTGGGTCGGAAGCGGGGCA
    >3-195873
    TTAACACATGCAAATCTAACGAAGTGCTCCTGGACG

The first sequence `TGCAAATCTAACGAAGTGCTCCTGGACG` occurs 460,089 times.

Convert the fasta format so that the number of occurrences comes right
after the sequence:

    TGCAAATCTAACGAAGTGCTCCTGGACG 460089
    CGTTATTTTACTTATTCCGTGGGTCGGAAGCGGGGCA 206928
    TTAACACATGCAAATCTAACGAAGTGCTCCTGGACG 195873

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/trimmed_fastq/mapped/fasta

# Collapse fasta files
for i in *fa; do
  srun -p scc-cpu --time=00:20:00 ~/bin/fastx_toolkit/fastx_collapser -i $i -o collapsed/${i%%.*}.fa &
done


# Format and sort data by sequence name
cd collapsed

for i in *.fa; do
  prefix=$(basename ${i%%.*})
  awk -v RS='\n>' -v ORS='\n>' -v OFS='' -F'\n' '{$1=$1 "\t"}1' $i | \
          awk 'BEGIN {FS = "-"}{print $2}' | awk '{print $2"\t"$1}' | \
          sed '$ d' | sort -k1,1  > formated/${prefix}.txt
done
```

## Merge data

Merge all raw read count into one large matrix with samples in columns
and sequence in rows. We used a java script that creates a bash command
using the unix function `join`. The bash script is then launched and the
output files are `merged_dataset.csv` and
`merged_dataset_with_header.csv`, the only difference being the added
header in the latter.

``` bash
# Convert underscore in hyphens so the suffix stay in the header
rename "_" "-" *txt

# specific the absolute path (. for current directory creates a bug). 
# Don't forget the final slash

# Load java
module load openjdk/17.0.11_9

directory="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/trimmed_fastq/mapped/fasta/collapsed/formated/"

java -jar /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/scripts/GenerateDatasetJoinShellScript/dist/GenerateDatasetJoinShellScript.jar \
    -fileEnding txt -directory $directory

# Remove txt suffix that are added in header of the file
sed -i 's/\.txt//g' header.csv

srun -p scc-cpu --time=01:00:00 bash merge_datasets.sh &
```

``` bash

# I need to remove the name of the first column (sequence)
sed -i 's/sequence//' header.csv

# Put back underscores in header
sed -i 's/-/_/g' header.csv

# Add header
cat header.csv merged_dataset.csv > cts_with_header.txt

unix2dos cts_with_header.txt

cut -d' ' -f1 merged_dataset.csv > sequences_sRNAs.txt

wc -l sequences_sRNAs.txt
56668221 sequences_sRNAs.txt

# 56M sRNAs => That will be heavy in R ...

# Reduce by keeping only sequence between 17 and 30
srun -p scc-cpu --time=01:00:00 awk 'length($1) < 31 { print }' merged_dataset.csv > merged_dataset_17_30nt.csv

# Most sRNAs have a row sum of 1, indicating they are present in 
# only one sample with one read count. 
# These are not going to help with the analysis so I can discard them
# Remove sRNA with lower than 5 read counts
srun -p scc-cpu --time=01:00:00 awk '{x=0;for(i=2;i<=NF;i++)x=x+$i} x>4 {print $0}' merged_dataset_17_30nt.csv > merged_dataset_17_30nt_countmin5.csv

wc -l merged_dataset_17_30nt_countmin5.csv
4102758 merged_dataset_17_30nt_countmin5.csv

# 4.1M, now it is manageable

# Check what is left if we remove smaller ones
srun -p scc-cpu --time=00:20:00 awk 'length($1) > 19 { print }' merged_dataset_17_30nt_countmin5.csv > merged_dataset_20_30nt_countmin5.csv


wc -l merged_dataset_20_30nt_countmin5.csv
3758317 merged_dataset_20_30nt_countmin5.csv


cat header.csv merged_dataset_20_30nt_countmin5.csv > merged_dataset_20_30nt_countmin5_with_header.csv

unix2dos merged_dataset_17_30nt_countmin5_with_header.csv

cut -d' ' -f1 merged_dataset_20_30nt_countmin5.csv > sequences_sRNAs_20_30nt_countmin5.txt
```

Get data in R and generate R objects

``` r
all_sRNAs_20_30nt <- read.table("data/srnaseq/sequences_sRNAs_20_30nt_countmin5.txt", 
                                quote="\"", comment.char="")

make_fasta(vector_sequence = all_sRNAs_20_30nt$V1, 
           path_output = "data/srnaseq/all_sRNAs_20_30nt_countmin5.fa")
```

``` r
cts <- read.table("data/srnaseq/merged_dataset_20_30nt_countmin5_with_header.csv", 
                  header=TRUE, row.names=1, check.names = FALSE)

# Create a more compact R object
saveRDS(cts, "data/srnaseq/cts.Rds")
```

3,758,317 sRNAs in total.

## PCA small RNA expression

``` r
# Import the cts matrix (not gene name is now the row name => required)

cts <- readRDS("data/srnaseq/cts.Rds")

# Upload the coldata file
coldata <- read.table("data/srnaseq/coldata.txt", header=T)

# Convert the variables into factors
col_names <- names(coldata)
coldata[,col_names] <- lapply(coldata[,col_names] , factor)

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)
```

``` r
# Create a DESeqDataSet object
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design= ~genotype)

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "genotype"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))


p <- ggplot(pcaData, aes(PC1, PC2, label=genotype, color=genotype)) +  
  xlab(paste0("PC1: ",percentVar[1],"% variance")) + 
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +  
  theme_bw() +  
  ggtitle("PCA sRNA expression") + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5))

p + geom_text(size = 3.5)
```

![](images/PCA_sRNA_samples.png)

Remove also sample b131xB73_rep1 which is likely to be b131 genotype.

## Discard b131xB73_rep1

Remove sample b131xB73_rep1 which is likely a contaminant based on the
A/T allele call and the PCA clustering:

``` r
# Import the cts matrix (not gene name is now the row name => required)
cts <- readRDS("data/srnaseq/cts.Rds")

# Upload the coldata file
coldata <- read.table("data/srnaseq/coldata.txt", header=T)

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)

# Create a DESeq2 matrix
dds <- DESeqDataSetFromMatrix(cts,
                  colData = coldata,
                  design = ~ NOR)

selection <- coldata %>% filter(genotype %in% c("b131","B73","b131xB73")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA sRNA expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

p
```

![](images/PCA_sRNA_b131_B73_b131xB73_with_b131xB73_rep1.png)
b131xB73_rep1 clearly clusters with b131_rep1 and b131_rep2.

``` r
cts <- readRDS("data/srnaseq/cts.Rds")

# Upload the coldata file
coldata <- read.table("data/srnaseq/coldata.txt", header=T)

# Remove b131xB73_rep1 from the data
coldata_sub <- coldata %>% filter(sample!="b131xB73_rep1") %>% droplevels()
idx <- colnames(cts) %in% coldata_sub$sample
cts_sub <- cts[,idx]

all(colnames(cts_sub) == coldata_sub$sample)

coldata <- coldata_sub
cts <- cts_sub

# Convert the variables into factors
col_names <- names(coldata)
coldata[,col_names] <- lapply(coldata[,col_names] , factor)

# Remove rows with no read count
keep <- rowSums(cts) > 0
cts_clean <-  cts[keep,]

# Save clean data
saveRDS(cts_clean, "data/srnaseq/cts_no_b131xB73_rep1.Rds")
saveRDS(coldata, "data/srnaseq/coldata_no_b131xB73_rep1.Rds")
```

## PCA sRNAs for each cross

``` r
# Import the cts matrix (not gene name is now the row name => required)
cts <- readRDS("data/srnaseq/cts_no_b131xB73_rep1.Rds")

# Upload the coldata file
coldata <- readRDS("data/srnaseq/coldata_no_b131xB73_rep1.Rds")

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)
```

### All crosses

``` r
# Create a DESeqDataSet object
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design= ~NOR)

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, label=sample, color=NOR)) +  
  xlab(paste0("PC1: ",percentVar[1],"% variance")) + 
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +  
  theme_bw() +  
  scale_color_manual(values=col) + 
  ggtitle("PCA sRNA expression") + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5))

p + geom_text(size = 3)
```

![](images/PCA_sRNA_cleaned_up.png)

``` r
# Create a DESeqDataSet object
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design= ~NOR)


idx <- nchar(rownames(cts)) > 19 & nchar(rownames(cts)) < 25

dds <- dds[idx, ]

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, label=sample, color=NOR)) +  
  xlab(paste0("PC1: ",percentVar[1],"% variance")) + 
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +  
  theme_bw() +  
  scale_color_manual(values=col) + 
  ggtitle("PCA sRNA (20-24nt) expression") + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5))

p + geom_text(size = 3)
```

![](images/PCA_sRNA_cleaned_up_20_24nt.png)

### B73, Mo17, B73xMo17

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromMatrix(cts,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA sRNA expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/PCA_sRNA_B73_Mo17_B73xMo17.png)

### b015, B73, B73xb015

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromMatrix(cts,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("b015","B73","B73xb015")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA sRNA expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

p + geom_text(size = 4)
```

![](images/PCA_sRNA_B73_b015_B73xb015.png)

``` r
# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR","heterozygous","homozygous"))

summary(res)

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>% rownames_to_column("geneID") %>% filter(padj < 0.05)

write.table(sigDEG, "data/srnaseq/sig_DEG_B73_b015_B73xb015.txt",
            quote=FALSE, row.names=FALSE, sep="\t")
```

### b131, B73, b131xB73

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromMatrix(cts,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("b131","B73","b131xB73")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA sRNA expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

p
```

![](images/PCA_sRNA_b131_B73_b131xB73.png)

### b172, B73, b172xB73

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromMatrix(cts,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("b172","B73","b172xB73")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]


vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA sRNA expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

p
```

![](images/PCA_sRNA_b172_b172xB73_B73.png)

### b172, B73, B73xb172

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromMatrix(cts,
                  colData = coldata,
                  design = ~ NOR)


selection <- coldata %>% filter(genotype %in% c("b172","B73","B73xb172")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]


vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA sRNA expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

p
```

![](images/PCA_sRNA_B73_B73xb172_b172.png)

### b172, B73, B73xb172, b172xB73

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromMatrix(cts,
                  colData = coldata,
                  design = ~ NOR)

selection <- coldata %>% filter(genotype %in% c("b172","B73","B73xb172","b172xB73")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA sRNA expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

p
```

![](images/PCA_sRNA_b172_B73_B73xb172_b172xB73.png)

### Mo17, m047, m047xMo17

``` r
# Create a DESeq2 matrix
dds <- DESeqDataSetFromMatrix(cts,
                  colData = coldata,
                  design = ~ NOR)

selection <- coldata %>% filter(genotype %in% c("Mo17","m047","m047xMo17")) %>% pull(sample)

dds <- dds[, colnames(dds) %in% selection]

vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA sRNA expression") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())

p
```

![](images/PCA_sRNA_Mo17_m047_m047xMo17.png)

## Reads per million analysis

### All data

``` r
# Import the cts matrix (not gene name is now the row name => required)
cts <- readRDS("data/srnaseq/cts_no_b131xB73_rep1.Rds")

# Upload the coldata file
coldata <- readRDS("data/srnaseq/coldata_no_b131xB73_rep1.Rds")

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)
```

``` r
m_cts <- as.matrix(cts)

# RPM normalize by dividing each value by the sum of the column and multiply by 1e6
rpm <- sweep(m_cts, 2, colSums(m_cts),`/`)
rpm <- rpm * 1e6

# Check, every column should sum to 1e6
colSums(rpm)
# 1e6

# Turn into dataframe
df_RPM <- as.data.frame(rpm)

# Put seq as variable and add size variable
df_RPM <- df_RPM %>% rownames_to_column(var="sequence")
df_RPM$size <- nchar(df_RPM$sequence)

# Set size and sequence as factor
df_RPM$size <- as.factor(df_RPM$size)
df_RPM$sequence <- as.factor(df_RPM$sequence)

df_RPM <- df_RPM %>% relocate(size, .after=sequence)

saveRDS(df_RPM, "data/srnaseq/df_RPM_all.Rds")

# Turn into a long list

# Move to long list
df_RPM_long <- df_RPM %>% gather(sample, RPM, B73_rep1:m047xMo17_rep3)

# sample as factor
df_RPM_long$sample <- as.factor(df_RPM_long$sample)

# Create a factor genotype to remove rep suffix
df_RPM_long$genotype <- sub("_.*", "", df_RPM_long$sample)

df_RPM_long$genotype <- as.factor(df_RPM_long$genotype)

# Save object
saveRDS(df_RPM_long, "data/srnaseq/df_RPM_long.Rds")
```

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")


long_df_rpm_size <- df_RPM_long %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

long_df_rpm_size$genotype <- sub("_.*", "", long_df_rpm_size$sample)
long_df_rpm_size$genotype <- as.factor(long_df_rpm_size$genotype)

long_df_rpm_size_mean <- long_df_rpm_size %>% group_by(size, genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


long_df_rpm_size_mean$genotype <- factor(long_df_rpm_size_mean$genotype, levels = c("B73", "Mo17", "b015", "b131", "b172", "m047", "B73xMo17", "B73xb015", "b131xB73", "B73xb172", "b172xB73", "m047xMo17"), ordered = T)


ggplot(long_df_rpm_size_mean, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

### sRNA expression overview

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")


long_df_rpm_size <- df_RPM_long %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

long_df_rpm_size$genotype <- sub("_.*", "", long_df_rpm_size$sample)
long_df_rpm_size$genotype <- as.factor(long_df_rpm_size$genotype)

long_df_rpm_size_mean <- long_df_rpm_size %>% group_by(size, genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


long_df_rpm_size_mean$genotype <- factor(long_df_rpm_size_mean$genotype, levels = c("B73", "Mo17", "b015", "b131", "b172", "m047", "B73xMo17", "B73xb015", "b131xB73", "B73xb172", "b172xB73", "m047xMo17"), ordered = T)


ggplot(long_df_rpm_size_mean, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/RPM_per_size_sRNA.png)

Show only B73, Mo17, and F1:

``` r
long_df_rpm_size_mean %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>%
ggplot(aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/RPM_per_size_sRNA_triplet_B73_Mo17_F1.png)

### Sequence diversity

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")

df_RPM_long_sum <- df_RPM_long %>% filter(RPM>0) %>% group_by(size, genotype) %>% 
  summarize(n_sum=n_distinct(sequence), .groups='drop')


df_RPM_long_sum$genotype <- factor(df_RPM_long_sum$genotype, levels = c("B73", "Mo17", "b015", "b131", "b172", "m047", "B73xMo17", "B73xb015", "b131xB73", "B73xb172", "b172xB73", "m047xMo17"), ordered = T)

p <- df_RPM_long_sum %>% 
  ggplot(aes(x = size, y = n_sum, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  theme_bw() +
  ggtitle("sRNA sequence diversity") +
  ylab("Number of sRNAs") +
  xlab("Size in nt") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())


p
```

![](images/sequence_diversity_sRNA.png)

## UNITAS analysis all sRNAs

Run UNITAS on all 3.7M sRNAs found across libraries

### Install software

Install UNITAS v1.9.1 from GitHub (<https://github.com/d-gebert/unitas>)

NB: rRNA annotation downloading was stopped version 1.9.0 and the server
from which the annotation files were downloaded is no longer available
(www.smallrnagroup.uni-mainz.de/data/UNITAS/SILVA_rRNA/). The sequences
there were originally obtained from the <https://www.arb-silva.de/>
website.

For replicability, I provided the two fasta files downloaded when the
server was still running and put them in `annotations/unitas_database`.
The two files should be copied into the folder `UNITAS_refdump_zea_mays`
once created (see code below).

``` bash
chmod +x unitas_1.9.1.pl

cpan install Archive::Extract Getopt::Long File::Path LWP::Simple

# LWP::Protocol::https already installed 
perldoc -l LWP::Protocol::https

# Get maize database, it will create the folder UNITAS_refdump_zea_mays
perl unitas_1.9.1.pl -refdump -species Zea_mays

# Copy manually rRNA annotations into tj
cp path/to/annotations/unitas_database/SILVA_rRNA.LSU UNITAS_refdump_zea_mays
cp path/to/annotations/unitas_database/SILVA_rRNA.SSU UNITAS_refdump_zea_mays
```

Database versions I used for the analysis:

    Genomic tRNA database version/date: ....... 24.01.2019 (dd.mm.yyyy)
    piRNA cluster database version/date: ...... 14.11.2024 (dd.mm.yyyy)
    Ensembl version/date: ..................... Release 96
    EnsemblGenomes version/date: .............. Release 43
    tRF-1 sequence data version/date: ......... 09.04.2019 (dd.mm.yyyy)
    tRNA-leader sequence data version/date: ... 09.04.2019 (dd.mm.yyyy)
    SILVA rRNA (SSU) database version/date: ... Release 132
    miRBase database version/date: ........ Release 22

### Get TE annotation

Get the TE annotation from B73 NAM5:

``` bash

# Integrate TE annotation in UNITAS output

# Download B73 NAM5 TE annotation
wget https://raw.githubusercontent.com/oushujun/MTEC/master/maizeTE02052020
# Note: This version was now put in the "history" folder. A new version is available (maizeTE04092026)
# with 40 new TEs annotated

# I just need to add the prefix "TE|" so that Unitas 
# classifies the mapped sRNAs in the TE category
seqkit replace -p ^ -r "TE|" maizeTE02052020.fa > maizeTE02052020_renamed.fa
```

### Run Unitas

Unitas runs with a mismatch allowance of 1 nt per default.

``` bash
# Run Unitas
perl unitas_1.9.1.pl -input all_sRNAs_20_30nt_countmin5.fa \
    -refseq maizeTE02052020_renamed.fa -species Zea_mays
```

#### R import

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")

# Fasta output of UNITAS
df_rRFs <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.rRNA.fas")
df_PC_genes <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.protein_coding.fas")
df_TEs_unitas <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.TE.fas")
df_tRFs_unitas <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.tRNA.fas")

df_RPM_long_unitas <- df_RPM_long %>%
  mutate(category = ifelse((sequence %in% df_tRFs_unitas$sequence),
    "tRNA", ifelse((sequence %in% df_rRFs$sequence), "rRNA",
      ifelse((sequence %in% df_PC_genes$sequence), "PC_genes",
        ifelse((sequence %in% df_TEs_unitas$sequence), "TEs", "others")
      )
    )
  ))

df_RPM_long_unitas$category <- as.factor(df_RPM_long_unitas$category)

saveRDS(df_RPM_long_unitas, "data/srnaseq/df_RPM_long_unitas.Rds")
```

#### Sequence diversity per category

``` r
df_RPM_long_unitas <- readRDS("data/srnaseq/df_RPM_long_unitas.Rds")

df_RPM_long_unitas_sum <- df_RPM_long_unitas %>% filter(RPM>0) %>% group_by(category, genotype) %>% summarize(n_sum=n_distinct(sequence), .groups='drop')

col <-c("#7b3294","#c2a5cf","#a6dba0","#008837","gray")

# Order categories
df_RPM_long_unitas_sum$category <- 
  factor(df_RPM_long_unitas_sum$category, levels = c("rRNA", "tRNA", "PC_genes", "TEs", "others"))

df_RPM_long_unitas_sum <- reorder_samples(df_RPM_long_unitas_sum)

ggplot(df_RPM_long_unitas_sum, 
             aes(x=genotype, y=n_sum, fill=category)) + 
  geom_bar(stat="identity", position="dodge") + 
  theme_bw() + 
  scale_fill_manual(values=col) +
  ylab("Number of sRNAs") + 
  xlab("") + 
  ggtitle("sRNA sequence diversity") + 
  theme(plot.title = element_text(hjust = 0.5))  + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

![](images/sRNA_sequence_diversity.png)

``` r
col <-c("#7b3294","#c2a5cf","#a6dba0","#008837","gray")

ggplot(df_RPM_long_unitas_sum, aes(x = genotype, y=n_sum, fill=category)) + 
  geom_bar(stat = "identity") +
  theme_bw() + 
  scale_fill_manual(values=col) +
  ylab("Number of sRNAs") + 
  xlab("") + 
  ggtitle("sRNA sequence diversity") + 
  theme(plot.title = element_text(hjust = 0.5))  + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  scale_y_continuous(labels = scales::comma_format()) +
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

![](images/sRNA_sequence_diversity_stack.png)

#### Expression per category

``` r
df_RPM_long_unitas_sum <- df_RPM_long_unitas %>% group_by(category, sample, genotype) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df_RPM_long_unitas_mean  <- df_RPM_long_unitas_sum %>% group_by(category, genotype) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')

# Order categories

col <-c("#7b3294","#c2a5cf","#a6dba0","#008837","gray")

# Order categories
df_RPM_long_unitas_mean$category <- 
  factor(df_RPM_long_unitas_mean$category, levels = c("rRNA", "tRNA", "PC_genes", "TEs", "others"))

df_RPM_long_unitas_mean <- reorder_samples(df_RPM_long_unitas_mean)


ggplot(df_RPM_long_unitas_mean, aes(x = genotype, y = RPM_mean, fill = category)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  scale_fill_manual(values=col) +
  ylab("RPM") +
  xlab("") +
  ggtitle("sRNA abundance per category") + 
   theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())+
    theme(axis.text.x = element_text(angle=45, hjust=1))
```

![](images/RPM_unitas_sRNA.png)

b015 and B73xb015 contain way more rRFs than other samples. Maybe it is
a response to stress, which also explain the large transcriptional
differences at the gene level.

#### Expression rRNA per size

##### B73, Mo17, B73xMo17

``` r
df_RPM_long_unitas <- readRDS("data/srnaseq/df_RPM_long_unitas.Rds")

long_df_rpm_size <- df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

long_df_rpm_size$genotype <- sub("_.*", "", long_df_rpm_size$sample)
long_df_rpm_size$genotype <- as.factor(long_df_rpm_size$genotype)

long_df_rpm_size_mean <- long_df_rpm_size %>% group_by(size, genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


long_df_rpm_size_mean$genotype <- factor(long_df_rpm_size_mean$genotype, levels = c("B73", "Mo17", "B73xMo17"), ordered = T)


ggplot(long_df_rpm_size_mean, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/rRF_RPM_per_size_B73_Mo17_B73xMo17.png)

The rRF profile looks like a degradation profile.

##### b015, B73, B73xb015

``` r
df_RPM_long_unitas <- readRDS("data/srnaseq/df_RPM_long_unitas.Rds")

long_df_rpm_size <- df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(genotype %in% c("b015","B73","B73xb015")) %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

long_df_rpm_size$genotype <- sub("_.*", "", long_df_rpm_size$sample)
long_df_rpm_size$genotype <- as.factor(long_df_rpm_size$genotype)

long_df_rpm_size_mean <- long_df_rpm_size %>% group_by(size, genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


long_df_rpm_size_mean$genotype <- factor(long_df_rpm_size_mean$genotype, levels = c("B73", "b015", "B73xb015"), ordered = T)


ggplot(long_df_rpm_size_mean, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/rRF_RPM_per_size_B73_b015_B73xb015.png) The degradation
profile is also present for b015 and B73xb015 but with higher RPM
values.

##### b131, B73, b131xB73

``` r
df_RPM_long_unitas <- readRDS("data/srnaseq/df_RPM_long_unitas.Rds")

long_df_rpm_size <- df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(genotype %in% c("b131","B73","b131xB73")) %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

long_df_rpm_size$genotype <- sub("_.*", "", long_df_rpm_size$sample)
long_df_rpm_size$genotype <- as.factor(long_df_rpm_size$genotype)

long_df_rpm_size_mean <- long_df_rpm_size %>% group_by(size, genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


long_df_rpm_size_mean$genotype <- factor(long_df_rpm_size_mean$genotype, levels = c("B73", "b131", "b131xB73"), ordered = T)


ggplot(long_df_rpm_size_mean, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/rRF_RPM_per_size_B73_b131_b131xB73.png)

##### b172, B73, B73xb172, b172xB73

``` r
long_df_rpm_size <- df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(genotype %in% c("B73", "b172", "b172xB73","B73xb172")) %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

long_df_rpm_size$genotype <- sub("_.*", "", long_df_rpm_size$sample)
long_df_rpm_size$genotype <- as.factor(long_df_rpm_size$genotype)

long_df_rpm_size_mean <- long_df_rpm_size %>% group_by(size, genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


long_df_rpm_size_mean$genotype <- factor(long_df_rpm_size_mean$genotype, levels = c("B73", "b172", "b172xB73","B73xb172"), ordered = T)


ggplot(long_df_rpm_size_mean, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/rRF_RPM_per_size_B73_b172_b172xB73_B73xb172.png)

Here it seems the hybrids have higher expression levels than the
parents.

##### Mo17, m047, m047xMo17

``` r
long_df_rpm_size <- df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(genotype %in% c("m047", "Mo17", "m047xMo17")) %>% group_by(size, sample) %>% 
  summarize(RPM=sum(RPM), nb_sequence=n(), .groups='drop') %>% 
  arrange(RPM)

long_df_rpm_size$genotype <- sub("_.*", "", long_df_rpm_size$sample)
long_df_rpm_size$genotype <- as.factor(long_df_rpm_size$genotype)

long_df_rpm_size_mean <- long_df_rpm_size %>% group_by(size, genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


long_df_rpm_size_mean$genotype <- factor(long_df_rpm_size_mean$genotype, levels = c("Mo17", "m047", "m047xMo17"), ordered = T)


ggplot(long_df_rpm_size_mean, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("sRNA expression profile") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/rRF_RPM_per_size_Mo17_m047_m047xMo17.png) Here it seems the
hybrid has higher expression levels than the parents.

## PCA for rRFS only

``` r
# Import the cts matrix (not gene name is now the row name => required)
cts <- readRDS("data/srnaseq/cts_no_b131xB73_rep1.Rds")

# Upload the coldata file
coldata <- readRDS("data/srnaseq/coldata_no_b131xB73_rep1.Rds")

df_rRFs <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.rRNA.fas")

idx <- rownames(cts) %in% df_rRFs$sequence

cts_sub <- cts[idx,]


### Check that sample names match in both files
all(colnames(cts) == coldata$sample)


# Create a DESeqDataSet object
dds <- DESeqDataSetFromMatrix(countData = cts_sub,
                              colData = coldata,
                              design= ~NOR)

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, label=sample, color=NOR)) +  
  xlab(paste0("PC1: ",percentVar[1],"% variance")) + 
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +  
  theme_bw() +  
  scale_color_manual(values=col) + 
  ggtitle("PCA sRNA expression") + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5))

p + geom_text(size = 3)
```

``` r
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE, pcsToUse=2:3)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC2, PC3, label=sample, color=NOR)) +  
  xlab(paste0("PC2: ",percentVar[1],"% variance")) + 
  ylab(paste0("PC3: ",percentVar[2],"% variance")) +  
  theme_bw() +  
  scale_color_manual(values=col) + 
  ggtitle("PCA sRNA expression") + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5))

p + geom_text(size = 3)
```

``` r
selection <- coldata %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% pull(sample)
selection <- coldata %>% filter(genotype %in% c("b015","B73","B73xb015")) %>% pull(sample)
selection <- coldata %>% filter(genotype %in% c("b131","B73","b131xB73")) %>% pull(sample)
selection <- coldata %>% filter(genotype %in% c("b172","B73","B73xb172")) %>% pull(sample)
selection <- coldata %>% filter(genotype %in% c("b172","B73","b172xB73")) %>% pull(sample)
selection <- coldata %>% filter(genotype %in% c("m047","Mo17","m047xMo17")) %>% pull(sample)
selection <- coldata %>% filter(genotype %in% c("b172","B73","B73xb172","b172xB73")) %>% pull(sample)

dds_sub <- dds[, colnames(dds) %in% selection]

# Variance stabilizing transformation
vsd <- vst(dds_sub, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

p <- ggplot(pcaData, aes(PC1, PC2, label=sample, color=NOR)) +  
  xlab(paste0("PC1: ",percentVar[1],"% variance")) + 
  ylab(paste0("PC2: ",percentVar[2],"% variance")) +  
  theme_bw() +  
  scale_color_manual(values=col) + 
  ggtitle("PCA sRNA expression") + 
  theme(axis.text.x = element_text(color="black"),
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5))

p + geom_text(size = 3)
```

1.  ### tRF analysis

#### Type of tRFs based on UNITAS

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")

# Fasta output of UNITAS
df_3p_CCA <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.genomic_3p-CCA-tRFs.fas")
df_3p_tRFs <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.genomic_3p-tRFs.fas")
df_3p_tiRNA <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.genomic_3p-tR-halves.fas")
df_5p_tRFs <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.genomic_5p-tRFs.fas")
df_5p_tiRNA <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.genomic_5p-tR-halves.fas")
df_misc_tRFs <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt//unitas.genomic_misc-tRFs.fas")
df_tRF_1 <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.genomic_tRF-1.fas")
df_tRNA_leader <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.genomic_tRNA-leader.fas")


# Annotate each sRNAs identified as a tRFs
df_RPM_long_tRF <- df_RPM_long %>%
  mutate(category = ifelse((sequence %in% df_3p_CCA$s), "3p-CCA-tRF",
    ifelse((sequence %in% df_3p_tiRNA$s), "3p-tiRNA",
      ifelse((sequence %in% df_3p_tRFs$s), "3p-tRF",
        ifelse((sequence %in% df_5p_tRFs$s), "5p-tRF",
          ifelse((sequence %in% df_5p_tiRNA$s), "5p-tiRNA",
            ifelse((sequence %in% df_misc_tRFs$s), "misc_tRF",
              ifelse((sequence %in% df_tRF_1$s), "tRF-1",
                ifelse((sequence %in% df_tRNA_leader$s), "tRNA-leader",
                  "others"
                )
              )
            )
          )
        )
      )
    )
  )
)

# Get rid of what is "others"
df_RPM_long_tRF_clean <-  df_RPM_long_tRF %>% filter(category!="others")

df_RPM_long_tRF <- df_RPM_long_tRF_clean
rm(df_RPM_long_tRF_clean)

df_RPM_long_tRF$category <- as.factor(df_RPM_long_tRF$category)

# Reorder samples
df_RPM_long_tRF <- reorder_samples(df_RPM_long_tRF)

saveRDS(df_RPM_long_tRF, "data/srnaseq/df_RPM_long_tRF.Rds")
```

##### RPM tRF per category

``` r
df_RPM_long_tRF <- readRDS("data/srnaseq/df_RPM_long_tRF.Rds")

df1 <- df_RPM_long_tRF %>% group_by(category, sample, genotype) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df2  <- df1 %>% group_by(category, genotype) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')


ggplot(df2, aes(x = genotype, y = RPM_mean, fill = category)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  ggtitle("sRNAs expression per category") + 
   theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

![](images/RPM_tRF_per_category.png)

#### Type of tRNA codons (OLD)

Use gtrnad database
(<https://gtrnadb.org/genomes/eukaryota/Zmays8/Zmays8-seq.html>) and
download the High confidence tRNA sequences (zeaMay8-tRNAs.fa).

``` bash
# Note that the version is frequently changed so this annotation is not available anymore
# Check the current version for maize on the website or use the Zmays7 provided in data
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/tRNA_analysis

wget https://gtrnadb.org/genomes/eukaryota/Zmays8/zeaMay8-tRNAs.fa

seqkit stats zeaMay8-tRNAs.fa
file              format  type  num_seqs  sum_len  min_len  avg_len  max_len
zeaMay8-tRNAs.fa  FASTA   DNA      1,104   82,769       71       75       91


# Load needed softwares
module load gcc/14.2.0 bowtie/1.3.1 samtools/1.21

# Build the bowtie index
bowtie-build -f zeaMay8-tRNAs.fa zeaMay8_tRNAs

# Map all sRNAs without mismatches allowed
srun -p scc-cpu --time=00:10:00 bowtie -n 0 -S --threads 16 -x zeaMay8_tRNAs -f all_sRNAs_18_40nt.fa  | \
    samtools sort | \
    samtools view -bS -F4 -o tRNA_all_mapped_sRNAs.bam &

# reads processed: 4534719
# reads with at least one alignment: 21347 (0.47%)
# reads that failed to align: 4513372 (99.53%)


# Recover seq names of the mapped sRNAs
samtools view tRNA_all_mapped_sRNAs.bam | cut -f1 > mapped_sRNA_seq.txt

# Recover from fasta file
seqkit grep -n -f mapped_sRNA_seq.txt all_sRNAs_18_40nt.fa > tRFs_18_40nt.fa

# Retrieve sequence name and tRNA codon
samtools view tRNA_all_mapped_sRNAs.bam | cut -f1,3 > tRNA_mapped_sRNAs_seq_codon.txt

# Keep only the codon name
while read i; do
  gene=$(echo "$i" | cut -f2 | cut -d- -f2,3)
  seq_name=$(echo "$i" | cut -f1)
  sequence=$(grep -A1 -w ">$seq_name" tRFs_18_40nt.fa | grep -v ">")
  echo $sequence $gene
done < tRNA_mapped_sRNAs_seq_codon.txt > tRFs_18_40nt_annotated.txt

# Replace spaces by tabs
cat tRFs_18_40nt_annotated.txt | tr -s " " '\t' > tRFs_18_40nt_annotated.tab.txt

unix2dos tRFs_18_40nt_annotated.tab.txt
```

``` r
df_RPM_long <-  readRDS("data/srnaseq/df_RPM_long.Rds")

tRFs_18_40nt_annotate <- read.delim("data/srnaseq/tRFs_18_40nt_annotated.tab.txt", header=FALSE)

colnames(tRFs_18_40nt_annotate) <- c("sequence","tRNA")
tRFs_18_40nt_annotate <- tRFs_18_40nt_annotate %>% mutate_at(1:2, as.factor)

df_RPM_long_tRF <- merge(df_RPM_long, tRFs_18_40nt_annotate, by="sequence")
```

##### RPM for all codons

``` r
df_RPM_long_tRF_per_type <- df_RPM_long_tRF %>% group_by(tRNA, sample, genotype) %>% summarize(RPM_sum=sum(RPM))

df_RPM_long_tRF_per_type_mean  <- df_RPM_long_tRF_per_type %>% group_by(tRNA, genotype) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')

df_RPM_long_tRF_per_type_mean <- reorder_samples(df_RPM_long_tRF_per_type_mean)


ggplot(df_RPM_long_tRF_per_type_mean, aes(x = tRNA, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("tRNA codons") +
  ggtitle("RPM for all tRNA codons") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  theme(axis.text.x = element_text(angle=90, hjust=1))+
  scale_y_continuous(labels = scales::comma_format())
```

![](images/RPM_tRFs_per_codon.png)

##### RPM tRF per codon

Keep top 8 for simpler display.

``` r
# Keep in descending order
top_8_tRNA <- df_RPM_long_tRF_per_type_mean %>% arrange(desc(RPM_mean)) %>% select(tRNA) %>% unique() %>% head(8)

df_RPM_long_tRF_per_type_mean_top_8 <- df_RPM_long_tRF_per_type_mean %>% filter(tRNA %in% top_8_tRNA$tRNA)


df_RPM_long_tRF_per_type_mean_top_8 <- reorder_samples(df_RPM_long_tRF_per_type_mean_top_8)

ggplot(df_RPM_long_tRF_per_type_mean_top_8, aes(x = tRNA, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("tRNA codons") +
  ggtitle("RPM for top 8 tRNA codons") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/RPM_tRFs_per_codon_top8.png)

##### RPM tRF per size

``` r
df_RPM_long <-  readRDS("data/srnaseq/df_RPM_long.Rds")
df_tRFs <- fasta_to_df("data/srnaseq/tRFs_18_40nt.fa")

df_RPM_long_tRF <- df_RPM_long %>% filter(sequence %in% df_tRFs$sequence)

long_df_rpm_size <- df_RPM_long_tRF %>% group_by(size, sample, genotype) %>% 
  summarize(RPM=sum(RPM), .groups='drop') %>% 
  arrange(RPM)

long_df_rpm_size_mean <- long_df_rpm_size %>% group_by(size, genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), sd=sd(RPM), .groups='drop')

long_df_rpm_size_mean <- reorder_samples(long_df_rpm_size_mean)


ggplot(long_df_rpm_size_mean, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("tRF - Expression levels (RPM)")+
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/tRF_RPM_per_size.png)

1.  

2.  ## rRF analysis

### rRFs mapping to 35S (T active allele)

``` bash
# Get B73 NAM5 genome (chromosome and contigs)
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0.fa.gz
gunzip Zm-B73-REFERENCE-NAM-5.0.fa.gz

echo -e "chr6\t16802261\t16808035\t35SS\t.\t-" > seq_35S_B73_T_allele.bed

bedtools getfasta -s -fi /mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/Zm-B73-REFERENCE-NAM-5.0.fa -bed seq_35S_B73_T_allele.bed > seq_35S_B73_T_allele.fa

# Rename sequence rDNA_35S_allele_T
sed -i '1 s/.*/>rDNA_35S_allele_T/' seq_35S_B73_T_allele.fa

bowtie-build -f seq_35S_B73_T_allele.fa seq_35S_B73_T_allele
```

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/mapping_35S

# Load needed softwares
module load gcc/14.2.0 bowtie/1.3.1 samtools/1.21

index="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rnaseq/mapping_35S_T_allele/seq_35S_B73_T_allele"

# Map with 1 mismatch allollwed
bowtie -v 1 -S --threads 4 -S -x $index -f ../all_sRNAs_20_30nt_countmin5.fa | samtools view -F 4 -b | samtools sort -o all_sRNAs_20_30nt_mapped_35S.bam -

# reads processed: 3758317
# reads with at least one alignment: 334316 (8.90%)
# reads that failed to align: 3424001 (91.10%)


# 333540 map to + strand (0), 776 map to - strand
samtools view all_sRNAs_20_30nt_mapped_35S.bam | cut -f2 | sort | uniq -c
 333540 0
    776 16


# Retrieve seq in fasta
samtools view all_sRNAs_20_30nt_mapped_35S.bam | cut -f1 > seqID.txt

seqkit grep -n -f seqID.txt ../all_sRNAs_20_30nt_countmin5.fa > all_sRNAs_20_30nt_35S.fa

# Get seq sRNA and start coordinate
# SAM file are 1-based start coordinate
samtools view all_sRNAs_20_30nt_mapped_35S.bam | cut -f10,4 > all_sRNAs_20_30nt_mapped_35S_start_map.txt
```

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")

all_sRNAs_20_30nt_mapped_35S_start_map <- read.delim("data/srnaseq/all_sRNAs_20_30nt_mapped_35S_start_map.txt", header=FALSE)

colnames(all_sRNAs_20_30nt_mapped_35S_start_map) <- c("pos","sequence")

# Now merge dataset
df_35S_mapped <- merge(all_sRNAs_20_30nt_mapped_35S_start_map, df_RPM_long, by="sequence")

# Save Rds
saveRDS(df_35S_mapped, "data/srnaseq/df_35S_mapped_all.Rds")
```

BED 35S

    cat annotations_35S.bed
    35S     0       1811    18S
    35S     2030    2186    5_8S
    35S     2407    5790    25S

Now plot RPM in function of position

``` r
df_35S_mapped <- readRDS("data/srnaseq/df_35S_mapped.Rds")

df1 <- df_35S_mapped %>% group_by(sample, genotype, sequence, pos) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df2  <- df1 %>% group_by(pos, sequence, genotype) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')

df2 <- reorder_samples(df2)

saveRDS(df2, "data/srnaseq/df_35S_mapped_summary.Rds")
```

### Position sRFs

``` r
df2 <- readRDS("data/srnaseq/df_35S_mapped_summary.Rds")

df3 <- df2 %>% group_by(sequence, pos) %>% summarize(RPM_sum=sum(RPM_mean), .groups='drop')

df3 %>% filter(RPM_sum > 10) %>%
  ggplot(aes(x = pos, y = RPM_sum)) +
  geom_point(aes(),size = 1.5) +
  annotate("rect", xmin = 0, xmax = 1811, ymin = 0, ymax = 50000, alpha = 0.1) +
  annotate("rect", xmin = 2030, xmax = 2186, ymin = 0, ymax = 50000, alpha = 0.1) +
  annotate("rect", xmin = 2407, xmax = 5790, ymin = 0, ymax = 50000, alpha = 0.1) +
  theme_bw() +
  ylab("RPM") +
  xlab("Position 45S") +
  ggtitle("RPM 35S-mapped sRNAs") +
  theme(axis.text.x = element_text(color = "black"), axis.text.y = element_text(color = "black"), axis.ticks = element_line(color = "black")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_x_continuous(labels = scales::comma_format())
```

``` r
# Keep only B73, Mo17, and B73xMo17

df2 <- readRDS("data/srnaseq/df_35S_mapped_summary.Rds")

df2 %>% filter(RPM_mean > 10) %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% 
  ggplot(aes(x = pos, y = RPM_mean)) +
  geom_point(aes(colour=genotype),size = 1.5) +
  annotate("rect", xmin = 0, xmax = 1811, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2030, xmax = 2186, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2407, xmax = 5790, ymin = 0, ymax = 5000, alpha = 0.1) +
  theme_bw() +
  ylab("RPM") +
  xlab("Position 45S") +
  ggtitle("RPM 45S-mapped sRNAs") +
  theme(axis.text.x = element_text(color = "black"), axis.text.y = element_text(color = "black"), axis.ticks = element_line(color = "black")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_x_continuous(labels = scales::comma_format())
```

``` r
df2 %>% filter(RPM_mean > 10) %>% filter(genotype %in% c("B73","b015","B73xb015")) %>% 
  ggplot(aes(x = pos, y = RPM_mean)) +
  geom_point(aes(colour=genotype),size = 1.5) +
  annotate("rect", xmin = 0, xmax = 1811, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2030, xmax = 2186, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2407, xmax = 5790, ymin = 0, ymax = 5000, alpha = 0.1) +
  theme_bw() +
  ylab("RPM") +
  xlab("Position 45S") +
  ggtitle("RPM 45S-mapped sRNAs") +
  theme(axis.text.x = element_text(color = "black"), axis.text.y = element_text(color = "black"), axis.ticks = element_line(color = "black")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_x_continuous(labels = scales::comma_format())
```

``` r
# Keep only B73, Mo17, and B73xMo17

df2 %>% filter(RPM_mean > 10) %>% filter(genotype %in% c("B73","b131","b131xB73")) %>% 
  ggplot(aes(x = pos, y = RPM_mean)) +
  geom_point(aes(colour=genotype),size = 1.5) +
  annotate("rect", xmin = 0, xmax = 1811, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2030, xmax = 2186, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2407, xmax = 5790, ymin = 0, ymax = 5000, alpha = 0.1) +
  theme_bw() +
  ylab("RPM") +
  xlab("Position 45S") +
  ggtitle("RPM 45S-mapped sRNAs") +
  theme(axis.text.x = element_text(color = "black"), axis.text.y = element_text(color = "black"), axis.ticks = element_line(color = "black")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_x_continuous(labels = scales::comma_format())
```

``` r
# Keep only B73, Mo17, and B73xMo17

df2 %>% filter(RPM_mean > 10) %>% filter(genotype %in% c("B73","b172","B73xb172")) %>% 
  ggplot(aes(x = pos, y = RPM_mean)) +
  geom_point(aes(colour=genotype),size = 1.5) +
  annotate("rect", xmin = 0, xmax = 1811, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2030, xmax = 2186, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2407, xmax = 5790, ymin = 0, ymax = 5000, alpha = 0.1) +
  theme_bw() +
  ylab("RPM") +
  xlab("Position 45S") +
  ggtitle("RPM 45S-mapped sRNAs") +
  theme(axis.text.x = element_text(color = "black"), axis.text.y = element_text(color = "black"), axis.ticks = element_line(color = "black")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_x_continuous(labels = scales::comma_format())
```

``` r
# Keep only B73, Mo17, and B73xMo17

df2 %>% filter(RPM_mean > 10) %>% filter(genotype %in% c("B73","b172","b172xB73")) %>% 
  ggplot(aes(x = pos, y = RPM_mean)) +
  geom_point(aes(colour=genotype),size = 1.5) +
  annotate("rect", xmin = 0, xmax = 1811, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2030, xmax = 2186, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2407, xmax = 5790, ymin = 0, ymax = 5000, alpha = 0.1) +
  theme_bw() +
  ylab("RPM") +
  xlab("Position 45S") +
  ggtitle("RPM 45S-mapped sRNAs") +
  theme(axis.text.x = element_text(color = "black"), axis.text.y = element_text(color = "black"), axis.ticks = element_line(color = "black")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_x_continuous(labels = scales::comma_format())
```

``` r
# Keep only B73, Mo17, and B73xMo17

df2 %>% filter(RPM_mean > 10) %>% filter(genotype %in% c("Mo17","m047","m047xMo17")) %>% 
  ggplot(aes(x = pos, y = RPM_mean)) +
  geom_point(aes(colour=genotype),size = 1.5) +
  annotate("rect", xmin = 0, xmax = 1811, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2030, xmax = 2186, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2407, xmax = 5790, ymin = 0, ymax = 5000, alpha = 0.1) +
  theme_bw() +
  ylab("RPM") +
  xlab("Position 45S") +
  ggtitle("RPM 45S-mapped sRNAs") +
  theme(axis.text.x = element_text(color = "black"), axis.text.y = element_text(color = "black"), axis.ticks = element_line(color = "black")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_x_continuous(labels = scales::comma_format())
```

### 35S-mapped rRFs RPM

``` r
df1 <- df_35S_mapped %>% filter(sample!="b131xB73_rep1") %>% group_by(sample, genotype) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df2 <- reorder_samples(df1)

df2 %>%  ggplot(aes(x = genotype, y = RPM_sum)) +
  stat_summary(
    fun = mean,
    geom = "col",
    fill="#33a02c",
    width = 0.7
  ) +
  stat_summary(
    fun.data = mean_sdl,
    fun.args = list(mult = 1),
    geom = "errorbar",
    width = 0.15
  ) +
  geom_jitter(
    width = 0.08,
    size = 2
  ) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5)) +
    ylab("Reads per million") +
    xlab("Genotype") +
    theme(axis.text.x = element_text(angle = 40, hjust = 1)) +  theme(axis.text.x = element_text(color="black"), 
        axis.text.y = element_text(color="black"),
        axis.ticks = element_line(color = "black")) + 
        theme(plot.title = element_text(hjust = 0.5)) + 
        scale_y_continuous(labels = scales::comma_format())
```

![](images/expression_35S_sRNA.png)

#### Statistics

Compare expression in each cross with mid-parent value

##### B73xMo17

``` r
data_sub <- df2 %>% filter(genotype %in% c("B73","Mo17","B73xMo17"))
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(RPM_sum~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(RPM_sum[NOR=="heterozygous"], RPM_sum[NOR=="homozygous"], var.equal=TRUE))
```

        Bartlett test of homogeneity of variances

    data:  RPM_sum by NOR
    Bartlett's K-squared = 0.0043509, df = 1, p-value = 0.9474


        Two Sample t-test

    data:  RPM_sum[NOR == "heterozygous"] and RPM_sum[NOR == "homozygous"]
    t = -1.0535, df = 7, p-value = 0.3271
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -125815.64   48257.99
    sample estimates:
    mean of x mean of y 
     306968.5  345747.3 

##### b015xB73

``` r
data_sub <- df2 %>% filter(genotype %in% c("B73","b015","B73xb015"))
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(RPM_sum~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(RPM_sum[NOR=="heterozygous"], RPM_sum[NOR=="homozygous"], var.equal=FALSE))
```

        Bartlett test of homogeneity of variances

    data:  RPM_sum by NOR
    Bartlett's K-squared = 3.3931, df = 1, p-value = 0.06547


        Welch Two Sample t-test

    data:  RPM_sum[NOR == "heterozygous"] and RPM_sum[NOR == "homozygous"]
    t = 0.065149, df = 5.8028, p-value = 0.9502
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -148690.9  156756.5
    sample estimates:
    mean of x mean of y 
     469641.1  465608.4 

##### b131xB73

``` r
data_sub <- df2 %>% filter(genotype %in% c("B73","b131","b131xB73"))
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(RPM_sum~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(RPM_sum[NOR=="heterozygous"], RPM_sum[NOR=="homozygous"], var.equal=TRUE))
```

        Bartlett test of homogeneity of variances

    data:  RPM_sum by NOR
    Bartlett's K-squared = 0.008408, df = 1, p-value = 0.9269


        Two Sample t-test

    data:  RPM_sum[NOR == "heterozygous"] and RPM_sum[NOR == "homozygous"]
    t = -1.0683, df = 6, p-value = 0.3265
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -179539.68   70412.25
    sample estimates:
    mean of x mean of y 
     317204.9  371768.6 

##### B73xb172

``` r
data_sub <- df2 %>% filter(genotype %in% c("B73","b172","B73xb172"))
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(RPM_sum~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(RPM_sum[NOR=="heterozygous"], RPM_sum[NOR=="homozygous"], var.equal=TRUE))
```

        Bartlett test of homogeneity of variances

    data:  RPM_sum by NOR
    Bartlett's K-squared = 0.099073, df = 1, p-value = 0.7529


        Two Sample t-test

    data:  RPM_sum[NOR == "heterozygous"] and RPM_sum[NOR == "homozygous"]
    t = 0.11557, df = 7, p-value = 0.9112
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -84143.46  92790.73
    sample estimates:
    mean of x mean of y 
     330593.1  326269.5 

##### b172xB73

``` r
data_sub <- df2 %>% filter(genotype %in% c("B73","b172","b172xB73"))
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(RPM_sum~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(RPM_sum[NOR=="heterozygous"], RPM_sum[NOR=="homozygous"], var.equal=TRUE))
```

        Bartlett test of homogeneity of variances

    data:  RPM_sum by NOR
    Bartlett's K-squared = 0.22009, df = 1, p-value = 0.639


        Two Sample t-test

    data:  RPM_sum[NOR == "heterozygous"] and RPM_sum[NOR == "homozygous"]
    t = 0.043578, df = 7, p-value = 0.9665
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -75717.57  78560.82
    sample estimates:
    mean of x mean of y 
     327691.1  326269.5 

##### m047xMo17

``` r
data_sub <- df2 %>% filter(genotype %in% c("Mo17","m047","m047xMo17"))
data_sub_2 <- merge.data.frame(data_sub, coldata, by="sample")

# Test homoscedasticity
bartlett.test(RPM_sum~NOR, data=data_sub_2)

# Compare means
with(data_sub_2, t.test(RPM_sum[NOR=="heterozygous"], RPM_sum[NOR=="homozygous"], var.equal=TRUE))
```

        Bartlett test of homogeneity of variances

    data:  RPM_sum by NOR
    Bartlett's K-squared = 0.10683, df = 1, p-value = 0.7438


        Two Sample t-test

    data:  RPM_sum[NOR == "heterozygous"] and RPM_sum[NOR == "homozygous"]
    t = 0.37536, df = 7, p-value = 0.7185
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     -100940.1  139033.8
    sample estimates:
    mean of x mean of y 
     387090.3  368043.4 

``` r
df1 <- df_35S_mapped %>% group_by(sample, genotype, size) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df2  <- df1 %>% group_by(genotype, size) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), sd=sd(RPM_sum), .groups='drop')

col <- c("#8c2d04","#fec44f", "#7fcdbb","#41b6c4","#1d91c0","#225ea8","#0c2c84")

df2 <- reorder_samples(df2)

ggplot(df2, aes(x = size, y = RPM_mean, fill = genotype)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ggtitle("45S-mapped sRNA RPM") +
  ylab("RPM") +
  xlab("Size in nt") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())
```

![](images/RPM_45S_mapped_sRNA_by_size.png)

1.  # miRNA analysis

Check expression of annotated miRNAs in the datasets.

``` bash
# Download list of mature miRNAs (Release 23.1 (Sep 2026))
wget https://www.mirbase.org/download/mature.fa

# Subset only miRNAs annotated in maize
seqkit grep -n -r -p '"Zea mays"' mature.fa > mature_zma.fa

# Replace U by T
cut -d' ' -f1 mature_zma.fa | sed 's/U/T/g' > mature_zma_U_to_T.fa

# Check number of sequences
grep -v ">" mature_zma_U_to_T.fa | sort | wc -l
331

# MIMA naming system (e.g. MIMAT0022262)
cut -d' '  -f2 mature_zma.fa | grep "MIMA" | sort | uniq | wc -l
331
# All sequences have unique identifier (Accession)

# Unique sequences
grep -v ">" mature_zma_U_to_T.fa | sort | uniq | wc -l
231

seqkit stats mature_zma_U_to_T.fa
file                  format  type  num_seqs  sum_len  min_len  avg_len  max_len
mature_zma_U_to_T.fa  FASTA   DNA        331    7,168       19     21.7       27

grep -v ">" mature_zma_U_to_T.fa | awk '{print length}' | sort | uniq -c
      6 19
     37 20
    176 21
     53 22
      9 23
     12 24
     32 25
      5 26
      1 27

# Most are 176 nt
```

### Expression levels

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")

df_miRNA <- fasta_to_df("data/annotations/mature_zma_U_to_T.fa")

df_miRNA$size <- nchar(df_miRNA$sequence)

df_miRNA$miR_family <- sub(".*(miR[0-9]+)[a-z]?.*", "\\1", df_miRNA$id)

# Keep only one entry by sequence
df_miRNA_RPM_annotated <- merge(df_RPM_long, df_miRNA, by="sequence")

df_miRNA_RPM_annotated$miR_family <- sub(".*(miR[0-9]+)[a-z]?.*", "\\1", df_miRNA_RPM_annotated$id)

df_miRNA_RPM_annotated_dup_removed <- df_miRNA_RPM_annotated %>% dplyr::select(sequence, RPM, sample, genotype, miR_family) %>% unique()

df_miRNA_unique <- df_miRNA_RPM_annotated_dup_removed %>% dplyr::select(sequence) %>% unique() %>% droplevels()

make_fasta(vector_sequence = as.vector(df_miRNA_unique$sequence), path_output = "data/annotations/miRNA.fa")

df1 <- df_miRNA_RPM_annotated_dup_removed %>% group_by(miR_family, sample, genotype) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df2  <- df1 %>% group_by(miR_family, genotype) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')

# Create family by splitting miRNA name
df_miRNA_RPM_annotated_high <- df_miRNA_RPM_annotated %>% filter(RPM>150)

df2 <- reorder_samples(df2)

# Keep famililes with miRNA with RPM > 50
list_family_to_keep <- unlist(as.vector(df2 %>% filter(RPM_mean > 50) %>% dplyr::select(miR_family) %>% unique()))

df2 %>% filter(miR_family %in% list_family_to_keep) %>% 
ggplot(aes(x = genotype, y = RPM_mean, fill = miR_family)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)) + 
  theme_bw() +
  ylab("RPM") +
  ggtitle("miRNA abundance") + 
   theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) +
  theme(axis.text.x = element_text(angle=40, hjust=1))
```

### DEG analysis

``` r
cts <- readRDS("data/srnaseq/cts.Rds")

# Upload the coldata file
coldata <- read.table("data/srnaseq/coldata.txt", header=T)

# Convert the variables into factors
col_names <- names(coldata)
coldata[,col_names] <- lapply(coldata[,col_names] , factor)

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)

coldata_sub <- coldata %>% filter(lane!="lane1") %>% filter(sample!="b131xB73_rep1") %>% droplevels()
idx <- colnames(cts) %in% coldata_sub$sample
cts_sub <- cts[,idx]

all(colnames(cts_sub) == coldata_sub$sample)

coldata <- coldata_sub
cts <- cts_sub

# Filter to retrieve only miRNAs
df_miRNA <- fasta_to_df("data/annotations/mature_zma_U_to_T.fa")

idx <- rownames(cts) %in% df_miRNA$sequence

cts_sub <- cts[idx,]

dds <- DESeqDataSetFromMatrix(countData = cts_sub,
                              colData = coldata,
                              design= ~ NOR)

# Perform differential expression analysis
dds <- DESeq(dds)

# Create a DESeqResults object
res <- results(dds, contrast = c("NOR","heterozygous","homozygous"))

summary(res)

DEG <- as.data.frame(res) %>% rownames_to_column("geneID")

sigDEG <- as.data.frame(res) %>% rownames_to_column("geneID") %>% filter(padj < 0.05)
```

``` r
dds <- DESeq(dds)

mat <- counts(dds, normalized=T)

# How many genes are not expressed at all
sum(rowSums(mat)==0)
# 12

# Keep only genes with som expression (otherwise, scaling will results in NaN)
mat_cleaned <- mat[rowSums(mat) != 0,]

# Transpose and z-scaled
mat.z <- t(apply(mat_cleaned, 1, scale))
colnames(mat.z) <- coldata$sample

Heatmap(mat.z, cluster_rows = T, cluster_columns = T, 
        column_labels = colnames(mat.z), name = "Z-score")
```

1.  

# TE-derived sRNAs expression relative to rRFs

See if hybridization is leading to a change in sRNA expression, as shown
in Barber et al 2012 (10.1073/pnas.1202073109)

## No normalization

### 24-nt

``` r
df_RPM_long_unitas <- readRDS("data/srnaseq/df_RPM_long_unitas.Rds")

df_RPM_24nt_TEs <- df_RPM_long_unitas %>% filter(size=="24") %>% filter(category=="TEs") %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% droplevels()

# Make sum RPM across all sequence for each sample

df_RPM_24nt_TEs_sum <- df_RPM_24nt_TEs %>% group_by(sample) %>%
  summarize(RPM=sum(RPM))

df_RPM_24nt_TEs_sum$genotype <- sub("_.*", "", df_RPM_24nt_TEs_sum$sample)
df_RPM_24nt_TEs_sum$genotype <- as.factor(df_RPM_24nt_TEs_sum$genotype)

df_RPM_24nt_TEs_mean <- df_RPM_24nt_TEs_sum %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')

df_RPM_24nt_TEs_mean <- reorder_samples(df_RPM_24nt_TEs_mean)

ggplot(df_RPM_24nt_TEs_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("genotype") +
  ggtitle("24-nt TEs") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

### 22-nt

``` r
df_RPM_long_unitas <- readRDS("data/srnaseq/df_RPM_long_unitas.Rds")

df_RPM_22nt_TEs <- df_RPM_long_unitas %>% filter(size=="22") %>% filter(category=="TEs") %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% droplevels()

# Make sum RPM across all sequence for each sample

df_RPM_22nt_TEs_sum <- df_RPM_22nt_TEs %>% group_by(sample) %>%
  summarize(RPM=sum(RPM))

df_RPM_22nt_TEs_sum$genotype <- sub("_.*", "", df_RPM_22nt_TEs_sum$sample)
df_RPM_22nt_TEs_sum$genotype <- as.factor(df_RPM_22nt_TEs_sum$genotype)

df_RPM_22nt_TEs_mean <- df_RPM_22nt_TEs_sum %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')

df_RPM_22nt_TEs_mean <- reorder_samples(df_RPM_22nt_TEs_mean)

ggplot(df_RPM_22nt_TEs_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Genotype") +
  ggtitle("22-nt TEs") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

## rRF normalization

``` r
df_RPM_rRFs <- df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% droplevels()

df_RPM_rRF_sum <- df_RPM_rRFs %>% group_by(sample, genotype) %>% 
  summarize(RPM=sum(RPM))

df_RPM_rRF_sum_mean <- df_RPM_rRF_sum %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')

ggplot(df_RPM_rRF_sum_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("genotype") +
  ggtitle("rRFs") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

### 24-nt TEs

Get total RPM of rRFs and use this as normalizer for 24-nt and 22-nt RPM
mapping TEs

``` r
df_RPM_rRF_sum <- df_RPM_rRFs %>% group_by(sample) %>% 
  summarize(RPM=sum(RPM))


df_RPM_24nt_TEs_norm <- df_RPM_24nt_TEs_sum

df_RPM_24nt_TEs_norm$RPM <- df_RPM_24nt_TEs_sum$RPM / df_RPM_rRF_sum$RPM

df_RPM_24nt_TEs_norm$genotype <- sub("_.*", "", df_RPM_24nt_TEs_norm$sample)
df_RPM_24nt_TEs_norm$genotype <- as.factor(df_RPM_24nt_TEs_norm$genotype)

df_RPM_24nt_TEs_norm_mean <- df_RPM_24nt_TEs_norm %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


df_RPM_24nt_TEs_norm_mean <- reorder_samples(df_RPM_24nt_TEs_norm_mean)

ggplot(df_RPM_24nt_TEs_norm_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Genotype") +
  ggtitle("24-nt TEs normalized with rRFs") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

### 22-nt TEs

``` r
df_RPM_rRFs <- df_RPM_long_unitas %>% filter(category=="rRNA") %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% droplevels()

df_RPM_rRF_sum <- df_RPM_rRFs %>% group_by(sample) %>% 
  summarize(RPM=sum(RPM))

df_RPM_22nt_TEs_norm <- df_RPM_22nt_TEs_sum

df_RPM_22nt_TEs_norm$RPM <- df_RPM_22nt_TEs_sum$RPM / df_RPM_rRF_sum$RPM

df_RPM_22nt_TEs_norm$genotype <- sub("_.*", "", df_RPM_22nt_TEs_norm$sample)
df_RPM_22nt_TEs_norm$genotype <- as.factor(df_RPM_22nt_TEs_norm$genotype)

df_RPM_22nt_TEs_norm_mean <- df_RPM_22nt_TEs_norm %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


df_RPM_22nt_TEs_norm_mean <- reorder_samples(df_RPM_22nt_TEs_norm_mean)

ggplot(df_RPM_22nt_TEs_norm_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Genotype") +
  ggtitle("22-nt TEs with rRF normalization") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

## miRNA normalization

``` r
df_miRNA <- fasta_to_df("data/srnaseq/unitas/fasta_20_30nt/unitas.miR.Zea_mays.fas")

df_RPM_miRNA <- df_RPM_long_unitas %>% filter(sequence %in% df_miRNA$sequence) %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% droplevels()

df_RPM_miRNA_sum <- df_RPM_miRNA %>% group_by(sample, genotype) %>% 
  summarize(RPM=sum(RPM))

df_RPM_miRNA_sum_mean <- df_RPM_miRNA_sum %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')

ggplot(df_RPM_miRNA_sum_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("genotype") +
  ggtitle("miRNA") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

### 24-nt TEs

``` r
df_RPM_24nt_TEs <- df_RPM_long_unitas %>% filter(size=="24") %>% filter(category=="TEs") %>% filter(genotype %in% c("B73","Mo17","B73xMo17")) %>% droplevels()

df_RPM_24nt_TEs_sum <- df_RPM_24nt_TEs %>% group_by(sample) %>%
  summarize(RPM=sum(RPM))

df_RPM_24nt_TEs_norm <- df_RPM_24nt_TEs_sum

df_RPM_24nt_TEs_norm$RPM <- df_RPM_24nt_TEs_sum$RPM / df_RPM_miRNA_sum$RPM

df_RPM_24nt_TEs_norm$genotype <- sub("_.*", "", df_RPM_24nt_TEs_norm$sample)
df_RPM_24nt_TEs_norm$genotype <- as.factor(df_RPM_24nt_TEs_norm$genotype)

df_RPM_24nt_TEs_norm_mean <- df_RPM_24nt_TEs_norm %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


df_RPM_24nt_TEs_norm_mean <- reorder_samples(df_RPM_24nt_TEs_norm_mean)

ggplot(df_RPM_24nt_TEs_norm_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Size in nt") +
  ggtitle("24nt TE with miRNA normalization") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

### 22-nt TEs

``` r
df_RPM_22nt_TEs_norm <- df_RPM_22nt_TEs_sum

df_RPM_22nt_TEs_norm$RPM <- df_RPM_22nt_TEs_sum$RPM / df_RPM_miRNA_sum$RPM

df_RPM_22nt_TEs_norm$genotype <- sub("_.*", "", df_RPM_22nt_TEs_norm$sample)
df_RPM_22nt_TEs_norm$genotype <- as.factor(df_RPM_22nt_TEs_norm$genotype)

df_RPM_22nt_TEs_norm_mean <- df_RPM_22nt_TEs_norm %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM)/n(), ngroup=n(), sd=sd(RPM), .groups='drop')


df_RPM_22nt_TEs_norm_mean <- reorder_samples(df_RPM_22nt_TEs_norm_mean)

ggplot(df_RPM_22nt_TEs_norm_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("Genotype") +
  ggtitle("22-nt TEs with miRNA normalization") +
  theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format()) + 
  theme(axis.text.x = element_text(angle=45, hjust=1))
```

1.  

# 

# A/T allele-specific expression analysis

Gather summaries from the RNA-seq and sRNA-seq data and plot % of T for
each sample.

``` r
df_AT_expression <- read.delim("data/AT_allele_specific_expression.txt")
df_AT_expression <- df_AT_expression %>% mutate_at(c(1,2,3), as_factor)
df_AT_expression <- df_AT_expression %>% mutate_at(4:8, as.numeric)

# Order genotype
df_AT_expression$genotype <- factor(df_AT_expression$genotype, levels = c("B73", "Mo17", "b015", "b131", "b172", "m047", "B73xMo17", "B73xb015", "b131xB73", "B73xb172", "b172xB73", "m047xMo17"), ordered = T)


df_AT_expression$genotype <- factor(df_AT_expression$genotype, levels = c("B73", "m047", "Mo17", "b015", "b131", "b172",  "B73xMo17", "m047xMo17", "B73xb015", "b131xB73", "B73xb172", "b172xB73"), ordered = T)

col <- c("#1f78b4","#33a02c")


df_AT_expression %>% ggplot(aes(x = genotype, y = fraction_T, fill = data)) +
  stat_summary(fun.y = mean, geom = "bar", position = "dodge") +
  stat_summary(fun.data = mean_se, geom = "errorbar", position = "dodge") +
  geom_point(aes(x = genotype), shape = 19, position = position_jitterdodge()) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values=col) +
  theme_light() +
  ylab("T/A allele expression ratio") +
  ggtitle("Allele T/A expression ratio") +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
```

![](images/allele_T_expression.png)

Remove b131xB73_rep1 that seems to be the wrong sample (probably b131
was used twice to make the sRNA-seq library b131xB73_rep1).

``` r
col <- c("#1f78b4","#33a02c")

df_AT_expression %>% filter(sample!="b131xB73_rep1") %>% ggplot(aes(x = genotype, y = fraction_T, fill = data)) +
  stat_summary(fun.y = mean, geom = "bar", position = "dodge") +
  stat_summary(fun.data = mean_se, geom = "errorbar", position = "dodge") +
  geom_point(aes(x = genotype), shape = 19, position = position_jitterdodge()) +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values=col) +
  theme_light() +
  ylab("T/A allele expression ratio") +
  ggtitle("Allele T/A expression ratio") +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
```

![](images/allele_T_expression_cleaned.png) Now the values across
biological replicates are consistant for each genotype.

``` r
df_AT_expression %>% filter(sample!="b131xB73_rep1") %>% filter(data=="RNA_seq") %>% ggplot(aes(x = genotype, y = fraction_T)) +
  stat_summary(fun.y = mean, geom = "bar", position = "dodge") +
  stat_summary(fun.data = mean_se, geom = "errorbar", position = "dodge") +
  geom_point(aes(x = genotype), shape = 19, position = position_jitterdodge()) +
  scale_y_continuous(labels = scales::percent) +
  theme_light() +
  ylab("T/A allele expression ratio") +
  ggtitle("Allele T/A expression ratio") +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
```

1.  # 

# Degradome analysis

# Data

Degradome library was made according to [Li et al.,
2018](https://doi.org/10.1186/s13007-019-0524-7).

![](images/library_structure_PARE.png)

Rename files and move them to workspace

``` bash

# Create a workspace to store data
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data/

while read i; do 
find /mnt/ceph-hdd/projects/scc_uanp_scholten/data/ngs_data/BGI_data/F22FTSEUHT1495_LIBogelR_degradome_NOR_NIL_pollen -type f -name $i -exec cp {} . \;
done < file_to_find

# Rename file for consistent names
while read i; do
$i
done < rename.txt

\ls -1 *gz
B73.fq.gz
B73xMo17.fq.gz
Mo17.fq.gz
b131.fq.gz
b131xB73.fq.gz
```

## Fastqc raw reads

``` bash

#!/bin/bash
#
#SBATCH --job-name=fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=10000
#SBATCH --output=log/fastqc.%A.%a.out
#SBATCH --error=log/fastqc.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=04:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-5

module load miniforge3

source activate bioinfo

input_path=$(find . -type f -name "*.fq.gz" | sed -n ${SLURM_ARRAY_TASK_ID}p)

fastqc $input_path -o fastqc_reports -t 8
```

``` bash

source activate bioinfo

multiqc .
```

## Trimming

Remove the 5’ sequence matching the EcoP15I recognition site, then the
3’ sequence containing the 3’ adaptor sequence, then remove all trimmed
sequences that are not 27-nt in length (expected length of the cutting
site of EcoP15I downstream of the recognition site).

``` bash
#!/bin/bash
#
#SBATCH --job-name=trimming_cutadapt
#SBATCH --nodes=1
#SBATCH --ntasks=6
#SBATCH --mem=16000
#SBATCH --output=log/slurm.%A.%a.out
#SBATCH --error=log/slurm.%A.%a.err
#SBATCH --partition=medium
#SBATCH --time=01:00:00
#SBATCH --array=1-5

module load apptainer/1.3.4

app_shortcut="apptainer run --bind /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data /sw/container/bioinformatics/cutadapt-5.0.sif"

input_path=$(find raw_fastq -type f -name "*.fq.gz" | sed -n ${SLURM_ARRAY_TASK_ID}p)
input_file=$(basename $input_path)
name_fastq=$(echo "$input_file" | cut -d_ -f1-3)

echo "Processing file $input_path"

if [ -e "trimmed_fastq/${name_fastq}.trimmed.fq.gz" ]; then
  echo "$trimmed_fastq/${name_fastq}.trimmed.fq.gz already exists, skip $input_path"
else
  $app_shortcut cutadapt -j 0 -g AGCAG --discard-untrimmed $input_path | \
  $app_shortcut cutadapt -j 0 -a AGATCGGAAGAGCACAC --discard-untrimmed - | \
  $app_shortcut cutadapt -j 0 -m 27 -M 27 -o trimmed_fastq/${name_fastq}.trimmed.fq.gz -
fi
```

``` bash
sbatch run_trimming.sh
```

## Fastqc trimmed reads

``` bash

#!/bin/bash
#
#SBATCH --job-name=fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=10000
#SBATCH --output=log/fastqc.%A.%a.out
#SBATCH --error=log/fastqc.%A.%a.err
#SBATCH --partition=scc-cpu
#SBATCH --time=04:00:00
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-5

module load miniforge3

source activate bioinfo

input_path=$(find . -type f -name "*.fq.gz" | sed -n ${SLURM_ARRAY_TASK_ID}p)

fastqc $input_path -o fastqc_reports -t 8
```

``` bash

source activate bioinfo

multiqc .
```

Report [here](data/degradome/fastqc/multiqc_report_trimmed.html)

``` bash

seqkit stats *gz
file                               format  type    num_seqs        sum_len  min_len  avg_len  max_len
B73_L1_1.fq.gz.trimmed.fq.gz       FASTQ   DNA   39,489,827  1,066,225,329       27       27       27
B73xMo17_L1_1.fq.gz.trimmed.fq.gz  FASTQ   DNA   34,685,260    936,502,020       27       27       27
Mo17_L1_1.fq.gz.trimmed.fq.gz      FASTQ   DNA   26,412,468    713,136,636       27       27       27
b131_L1_1.fq.gz.trimmed.fq.gz      FASTQ   DNA   34,601,558    934,242,066       27       27       27
b131xB73_L1_1.fq.gz.trimmed.fq.gz  FASTQ   DNA   23,530,070    635,311,890       27       27       27
```

I retrieved here between 47%-57% reads (23-39M reads):

| name     | raw        | filtered   | % left |
|----------|------------|------------|--------|
| b131     | 60,947,206 | 34,601,558 | 57%    |
| b131xB73 | 50,033,986 | 23,530,070 | 47%    |
| B73      | 69,981,483 | 39,489,827 | 56%    |
| B73xMo17 | 64,517,900 | 34,685,260 | 54%    |
| Mo17     | 46,577,577 | 26,412,468 | 57%    |

## Mapping

``` bash

mkdir -p mapped/fasta/collapsed/formated

#!/bin/bash
#SBATCH --job-name=bowtie2
#SBATCH --output=slurm/job-%x-%j.out
#SBATCH --error=slurm/job-%x-%j.err
#SBATCH --cpus-per-task=8
#SBATCH --mem=12G
#SBATCH --time=00:40:00
#SBATCH --partition=medium
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de
#SBATCH --array=1-5

module load gcc/14.2.0 samtools/1.21 bowtie/1.3.1

index="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/bowtie_index/index_Zm_B73_NAM5"

fastq_file=$(sed -n ${SLURM_ARRAY_TASK_ID}p list_files.txt)

bowtie -S -l 37 -n 1 -x $index --threads 8 -q $fastq_file | \
  samtools sort | samtools view -F 4 -b -o mapped/${fastq_file%%.*}.bam -

# Convert to fasta
samtools fasta -F 4 mapped/${fastq_file%%.*}.bam > mapped/fasta/${fastq_file%%.*}.fa
```

## Format data

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data/trimmed_fastq/mapped/fasta

# Collapse fasta files
for i in *fa; do
  srun -p scc-cpu --time=00:20:00 ~/bin/fastx_toolkit/fastx_collapser -i $i -o collapsed/${i%%.*}.fa &
done

seqkit stats *fa
processed files:  5 / 5 [======================================] ETA: 0s. done
file         format  type   num_seqs      sum_len  min_len  avg_len  max_len
B73.fa       FASTA   DNA   8,764,233  236,634,291       27       27       27
B73xMo17.fa  FASTA   DNA   7,519,844  203,035,788       27       27       27
Mo17.fa      FASTA   DNA   6,202,922  167,478,894       27       27       27
b131.fa      FASTA   DNA   8,090,611  218,446,497       27       27       27
b131xB73.fa  FASTA   DNA   6,526,856  176,225,112       27       27       27


# Format and sort data by sequence name
for i in *.fa; do
  prefix=$(basename ${i%%.*})
  awk -v RS='\n>' -v ORS='\n>' -v OFS='' -F'\n' '{$1=$1 "\t"}1' $i | \
          awk 'BEGIN {FS = "-"}{print $2}' | awk '{print $2"\t"$1}' | \
          sed '$ d' | sort -k1,1  > formated/${prefix}.txt
done
```

## Merge data

``` bash
# Convert underscore in hyphens so the suffix stay in the header
rename "_" "-" *txt

# specific the absolute path (. for current directory creates a bug). 
# Don't forget the final slash

# Load java
module load openjdk/17.0.11_9

directory="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data/trimmed_fastq/mapped/fasta/collapsed/formated/"

java -jar /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq/scripts/GenerateDatasetJoinShellScript/dist/GenerateDatasetJoinShellScript.jar \
    -fileEnding txt -directory $directory

# Remove txt suffix that are added in header of the file
sed -i 's/\.txt//g' header.csv

srun -p scc-cpu --time=01:00:00 bash merge_datasets.sh &

# I need to remove the name of the first column (sequence)
sed -i 's/sequence//' header.csv

# Put back underscores in header
sed -i 's/-/_/g' header.csv


wc -l merged_dataset.csv
22547584 merged_dataset.csv
# 22.5M sequences

# Add header
cat header.csv merged_dataset.csv > cts_with_header.txt

unix2dos cts_with_header.txt

cut -d' ' -f1 merged_dataset.csv > sequences_degradome.txt
```

## PCA expression

``` r
# Import the cts matrix (not gene name is now the row name => required)
cts <- read.table("data/degradome/cts_with_header.txt", header=TRUE, row.names=1, check.names = FALSE)

# Create a more compact R object
saveRDS(cts,"data/degradome/cts.Rds")
```

``` r
cts <- readRDS("data/degradome/cts.Rds")

# Upload the coldata file
coldata <- data.frame(
  sample = c("B73", "B73xMo17", "Mo17", "b131", "b131xB73"),
  NOR = c("homozygous", "heterozygous", "homozygous", "homozygous", "heterozygous")
, stringsAsFactors = FALSE)

# Convert the variables into factors
coldata[,names(coldata)] <- lapply(coldata[,names(coldata)] , factor)

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)
```

``` r
# Create a DESeqDataSet object
dds <- DESeqDataSetFromMatrix(countData = cts,
                              colData = coldata,
                              design= ~NOR)

# Variance stabilizing transformation
vsd <- vst(dds, blind=TRUE)

# Create PCA
pcaData <- plotPCA(vsd, intgroup=c("sample", "NOR"), returnData=TRUE)

# Get percentage variation
percentVar <- round(100 * attr(pcaData, "percentVar"))

col <- c("#1b9e77","#d95f02")

ggplot(pcaData, aes(PC1, PC2, color = NOR, label = sample)) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA degradome") +
  theme_bw() +
  scale_color_manual(values=col) + 
  geom_text(size = 4) +
  theme(
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.ticks = element_line(color = "black")
  ) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format())
```

![](images/PCA_degradome.png) B73 and B73 NOR NILs cluster on one side,
Mo17 on the other and the canonical F1 in the middle. The patterns is
close to sRNA or RNA-seq PCAs and suggest that the samples are correct.

## Cleaveland analysis

### Installation

Clone Cleaveland repository from
<https://github.com/MikeAxtell/CleaveLand4> and install dependencies
(see Cleaveland documentation).

Install Cleaveland

``` bash
git clone  https://github.com/MikeAxtell/CleaveLand4
```

Install RNA-Vienna (2.7.1) <https://www.tbi.univie.ac.at/RNA/>

``` bash
wget https://www.tbi.univie.ac.at/RNA/download/sourcecode/2_7_x/ViennaRNA-2.7.1.tar.gz

tar -zxvf ViennaRNA-2.7.1.tar.gz
cd ViennaRNA-2.7.1
./configure --prefix=~/bin/ViennaRNA/bin
make install

# Test
RNAplex --version
RNAplex 2.7.1
```

Install Math::CDF perl module. This one was a pain to install on the
HPC. What is important is to use the same version of perl to install the
module and to run it and install it locally (`--local-lib=~/perl5`).

``` bash
# v5.40.0 => glogin11 and 12
module load perl/5.40.0-syohai7

# Install module with cpan minus
cpanm --local-lib=~/perl5 Math::CDF

# To uninstall the module
# cpanm --local-lib=~/perl5 --uninstall Module::Name

# Check installation
perl -mMath::CDF -e 'print "Success! Version: $Math::CDF::VERSION\n"'
# Success! Version: 0.1

# Add path in .bashrc
echo 'export PERL5LIB="$HOME/perl5/lib/perl5:$PERL5LIB"' >> ~/.bashrc
echo 'export PATH="$HOME/perl5/bin:$PATH"' >> ~/.bashrc
```

Modify `#!/usr/bin/perl -w` to `#!/usr/bin/env perl` in `CleaveLand4.pl`
so that it uses the Perl version I load on the environment
(perl/5.40.0-syohai7).

### Generate degradome density files

Convert fastq files into fasta files

``` bash

## Generate degradome density files
for i in *fq.gz; do
  seqkit fq2fa $i -o ${i%%.*}.trimmed.fa
done
```

Normal run to build of the degradome \_dd files using 2 miRNAs sequences
(doesn’t matter what sequences but cleaveland need the -u argument).

Get cDNA sequences of B73 NAM5

``` bash
# Get cDNA sequences
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa.gz
gunzip Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa.gz


seqkit fx2tab -n -l Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa |
awk -F'\t' '
{
    split($1, a, "_")
    gene = a[1]

    if (!(gene in max) || $2 > max[gene]) {
        max[gene] = $2
        best[gene] = $1
    }
}
END {
    for (gene in best)
        print best[gene]
}' > longest_ids.txt

seqkit grep -f longest_ids.txt Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa > Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa

seqkit stats Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.*fa
processed files:  2 / 2 [======================================] ETA: 0s. done
file                                                           format  type  num_seqs      sum_len  min_len  avg_len  max_len
Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa                   FASTA   DNA     72,539  131,706,600      201  1,815.7   17,036
Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa  FASTA   DNA     39,756   64,424,845      201  1,620.5   17,036

# Check that all genes are there
grep ">" Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa | cut -d_ -f1 | sort | uniq | wc -l
39756

grep ">" Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa | cut -d_ -f1 | sort | uniq | wc -l
39756
```

This reduce the number of transcripts from 72,539 to 39,756

``` bash
# Generate miR168a_sRNA.fa
cat miR168a_sRNA.fa
>zma-miR168a-5p
AGAAUCUUGAUGAUGCUGCA
```

``` bash
\ls -1 *.trimmed.fa  > list_fasta.txt
```

``` bash

#!/bin/bash
#
#SBATCH --job-name=Cleaveland
#SBATCH --mem=10G
#SBATCH --time=48:00:00
#SBATCH --partition=scc-cpu
#SBATCH --output=slurm/%x-%j.out
#SBATCH --error=slurm/%x-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load gcc/14.2.0 openmpi/5.0.6 bowtie samtools perl/5.40.0 r/4.5.2

export PATH="$HOME/bin/CleaveLand4/GSTAr_v1-0:$PATH"

while read fasta_file; do
  perl ~/bin/CleaveLand4/CleaveLand4_v1.pl -e $fasta_file -u miR168a_sRNA.fa \
    -n Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa \
    -o analysis_miR168a/degradome_plots_${fasta_file%%.*} -t > analysis_miR168a/results_miR168a_${fasta_file%%.*}.txt
done < list_fasta.txt
```

#### Summary density files

    head -n 12 *_dd.txt

    ==> B73.trimmed.fa_dd.txt <==
    # CleaveLand4 degradome density
    # Wed Sep 30 15:56:55 CEST 2026
    # Degradome Reads:B73.trimmed.fa
    # Transcriptome:Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa
    # TranscriptomeCharacters:64424845
    # Mean Degradome Read Size:27
    # Estimated effective Transcriptome Size:63351433
    # Category 0:21348
    # Category 1:17070
    # Category 2:1548966
    # Category 3:1324739
    # Category 4:2651047

    ==> B73xMo17.trimmed.fa_dd.txt <==
    # CleaveLand4 degradome density
    # Wed Sep 30 16:07:07 CEST 2026
    # Degradome Reads:B73xMo17.trimmed.fa
    # Transcriptome:Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa
    # TranscriptomeCharacters:64424845
    # Mean Degradome Read Size:27
    # Estimated effective Transcriptome Size:63351433
    # Category 0:21112
    # Category 1:19172
    # Category 2:1416846
    # Category 3:1167842
    # Category 4:2401153

    ==> Mo17.trimmed.fa_dd.txt <==
    # CleaveLand4 degradome density
    # Wed Sep 30 16:15:19 CEST 2026
    # Degradome Reads:Mo17.trimmed.fa
    # Transcriptome:Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa
    # TranscriptomeCharacters:64424845
    # Mean Degradome Read Size:27
    # Estimated effective Transcriptome Size:63351433
    # Category 0:19234
    # Category 1:18635
    # Category 2:1204886
    # Category 3:841884
    # Category 4:2219953

    ==> b131.trimmed.fa_dd.txt <==
    # CleaveLand4 degradome density
    # Wed Sep 30 16:24:59 CEST 2026
    # Degradome Reads:b131.trimmed.fa
    # Transcriptome:Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa
    # TranscriptomeCharacters:64424845
    # Mean Degradome Read Size:27
    # Estimated effective Transcriptome Size:63351433
    # Category 0:20399
    # Category 1:18644
    # Category 2:1453975
    # Category 3:1168104
    # Category 4:2508787

    ==> b131xB73.trimmed.fa_dd.txt <==
    # CleaveLand4 degradome density
    # Wed Sep 30 16:32:49 CEST 2026
    # Degradome Reads:b131xB73.trimmed.fa
    # Transcriptome:Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa
    # TranscriptomeCharacters:64424845
    # Mean Degradome Read Size:27
    # Estimated effective Transcriptome Size:63351433
    # Category 0:18577
    # Category 1:16912
    # Category 2:1147310
    # Category 3:798374
    # Category 4:2288053

The numbers are quite similar across samples.

| Peak category | B73       | Mo17      | B73xMo17  | b131      | b131xB73  |
|---------------|-----------|-----------|-----------|-----------|-----------|
| 0             | 21,348    | 19,234    | 21,112    | 20,399    | 18,577    |
| 1             | 17,070    | 18,635    | 19,172    | 18,644    | 16,912    |
| 2             | 1,548,966 | 1,204,886 | 1,416,846 | 1,453,975 | 1,147,310 |
| 3             | 1,324,739 | 841,884   | 1,167,842 | 1,168,104 | 798,374   |
| 4             | 2,651,047 | 2,219,953 | 2,401,153 | 2,508,787 | 2,288,053 |

### Check miR168 degradome profile

miR168 also acts as positive control as we know its target.

``` r
list_files <- c("results_miR168a_B73.txt",
                "results_miR168a_Mo17.txt",
                "results_miR168a_B73xMo17.txt",
                "results_miR168a_b131.txt",
                "results_miR168a_b131xB73.txt")

list_cleaveland <- list()

for (i in 1:length(list_files)){
  list_cleaveland[[list_files[[i]]]] <- format_cleaveland_output(paste("data/degradome/cleaveland_output/analysis_miR168a/",list_files[[i]],sep=""))
}

# Rename
names(list_cleaveland) <- c("B73","Mo17","B73xMo17","b131","b131xB73")

list_cleaveland_sig <- lapply(list_cleaveland, \(df) {
  df |> filter(
    DegradomeCategory ==0,
    DegradomePval <0.05
  )
})

# Check overlap geneID
list_geneID <- lapply(list_cleaveland_sig, function(x) unique(x$geneID))



venn_obj <- venn.diagram(
  x = list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

![](images/overlap_target_miR168.png)

``` r
writeLines(Reduce(union, list_geneID))
```

Zm00001eb062460 Zm00001eb303810 Zm00001eb355240 Zm00001eb387280
Zm00001eb432100 Zm00001eb265610

### Understand p-value calculation

file.fasta_dd.txt provides the following information in header:

    # TranscriptomeCharacters   131706600
    # Mean Degradome Read Size  27
    # Estimated effective Transcriptome Size    129748047
    # Category 0    20803
    # Category 1    27670
    # Category 2    725444
    # Category 3    577507
    # Category 4    1735961

The Estimated effective Transcriptome Size (in nt) and the number of
degradome peak of each category is given.

Description of p-value calculation from Cleaveland4 manual:

> The p-value takes into account both the noise in the degradome density
> file and the quality of the small RNA-transcriptome alignment. First,
> the chances of observing a degradome ‘peak’ of the given category by
> random chance is calculated. The chance is the total number of peaks
> of the given category divided by the effective transcriptome size\*.
> Then, the quality of the alignment is simply the rank of the alignment
> in the GSTAr alignment file (which is either sorted by MFE ratio
> \[default\] or by Allen et al. score). The p-value is calculated as
> the binomial probability of observing one or more ‘hits’ in ‘x’ trials
> given probability ‘c’, where ‘x’ is the rank of the alignment, and ‘c’
> is the chance described above.

> The effective transcriptome size is the total number of bases in the
> transcriptome - (n \* mean_read_size), where ‘n’ is the number of
> transcripts. This adjustment accounts for the fact that the very ends
> of the transcripts could not possibly have any mapped 5’ ends.

``` r
transcriptome_size <- 129748047
p_cat0 <- 20803/transcriptome_size
p_cat1 <- 27670/transcriptome_size
p_cat2 <- 725444/transcriptome_size
p_cat3 <- 577507/transcriptome_size
p_cat4 <- 1735961/transcriptome_size

# If the sRNA X returns 4 aligments in GSTaR, Cleaveland order them by decreasing MFEratio (or increasing Allen's score) and assign a p-value to each

# First alignment is category 0
pbinom(0, size=1, prob=p_cat0, lower.tail=F)
# 0.0001603338

# Second alignment is category 1
pbinom(0, size=2, prob=p_cat1, lower.tail=F)
# 0.0004264735

# Third alignment is category 3
pbinom(0, size=3, prob=p_cat3, lower.tail=F)
# 0.01329362

# Fourth alignment is category 4
pbinom(0, size=4, prob=p_cat4, lower.tail=F)
# 0.05245339
```

The 3 first alignments return a significant p-values but not the fourth.
This because it much more likely for a sRNA to map a degradome peak of
category 4 because there are many more of these peaks.

### miRNA analysis

Find all miRNAs in our data

``` r
df_miRNA <- fasta_to_df("data/annotations/mature_zma_U_to_T.fa")

cts <- readRDS("data/srnaseq/cts_17_30nt_no_b131xB73_rep1.Rds")

seq_cts <- rownames(cts)

seq_cts_miRNA <- intersect(seq_cts, df_miRNA$sequence)

# 92 sequences

make_fasta(seq_cts_miRNA, "data/srnaseq/miRNA_in_dataset.fa")
```

Only 92 sequences so run directly Cleaveland

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data/trimmed_fastq/cleaveland_run


#!/bin/bash
#
#SBATCH --job-name=Cleaveland
#SBATCH --mem=10G
#SBATCH --time=48:00:00
#SBATCH --partition=scc-cpu
#SBATCH --output=slurm/%x-%j.out 
#SBATCH --error=slurm/%x-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load gcc/14.2.0 openmpi/5.0.6 bowtie samtools perl/5.40.0 r/4.5.2

export PATH="$HOME/bin/CleaveLand4/GSTAr_v1-0:$PATH"

while read degradome_file; do
  perl ~/bin/CleaveLand4/CleaveLand4_v1.pl \
  -u analysis_miRNA/miRNA_in_dataset.fa \
  -d $degradome_file \
  -n Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa \
  -c 2 \
  -p 0.05 \
  -r 0.8 \
  -o analysis_miRNA/degradome_plots_miRNA_${degradome_file%%.*} -t > \
  analysis_miRNA/results_miRNA_${degradome_file%%.*}.txt
done < list_degradome_files.txt
```

Job did 2 samples in 6 hours, need to relaunch for last 4 samples

#### Import in R

``` r
list_files <- c("results_miRNA_B73.txt",
                "results_miRNA_Mo17.txt",
                "results_miRNA_B73xMo17.txt",
                "results_miRNA_b131.txt",
                "results_miRNA_b131xB73.txt")

list_cleaveland <- list()

for (i in 1:length(list_files)){
  list_cleaveland[[list_files[[i]]]] <- format_cleaveland_output(paste("data/degradome/cleaveland_output/analysis_miRNA/",list_files[[i]],sep=""))
}

names(list_cleaveland) <- c("B73","Mo17","B73xMo17","b131","b131xB73")

saveRDS(list_cleaveland, "data/degradome/cleaveland_output/analysis_miRNA/list_cleaveland.Rds")
```

``` r
# Check overlap geneID
list_geneID <- lapply(list_cleaveland, function(x) unique(x$geneID))

venn_obj <- venn.diagram(
  x = list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

![](images/overlap_target_genes_miRNA.png)

``` r
common_target <- Reduce(intersect, list_geneID)

writeLines(common_target)

lp <- perform_GO(common_target)

lp[[1]]
lp[[2]]
lp[[3]]
```

Zm00001eb000690 Zm00001eb033440 Zm00001eb052070 Zm00001eb056050
Zm00001eb062460 Zm00001eb074460 Zm00001eb085030 Zm00001eb105640
Zm00001eb135910 Zm00001eb143020 Zm00001eb143110 Zm00001eb150140
Zm00001eb169410 Zm00001eb185290 Zm00001eb186770 Zm00001eb199880
Zm00001eb217440 Zm00001eb223610 Zm00001eb247720 Zm00001eb249840
Zm00001eb265610 Zm00001eb269150 Zm00001eb303810 Zm00001eb322280
Zm00001eb326550 Zm00001eb337970 Zm00001eb355240 Zm00001eb364210
Zm00001eb387280 Zm00001eb404260 Zm00001eb421340 Zm00001eb429450
Zm00001eb430300

How many miRNAs target these genes

``` r
# Check overlap geneID
list_query <- lapply(list_cleaveland, function(x) unique(x$query_seq))

common_query <- Reduce(intersect, list_query)
```

20 sequences

`writeLines(common_query)`

TCGGACCAGGCTTCAATCCCT TCGGACCAGGCTTCAATCCCTT TCGGACCAGGCTTCATTCCTC
TCGGACCAGGCTTCATTCCCC CTGCACTGCCTCTTCCCTGGC AGAATCTTGATGATGCTGCA
TGCCTGGCTCCCTGTATGCCA TTCCACAGCTTTCTTGAACTT TGACTGAGCCGTGCCAATATC
TGCAGTTGTTGTCTCAAGCTT TCCAAAGGGATCGCATTGATC TGACAGAAGAGAGAGAGCACA
TGGAGAAGCAGGGCACGTGCA TTGGCATTCTGTCCACCTCC TGACAGAAGAGAGTGAGCAC
TTTGGAGTGAAGGGAGCTCTG TGATTGAGCCGTGCCAATATC TGATTGAGCCGCGCCAATATC
TTGAGCCGTGCCAATATCAC GGAATCTTGATGATGCTGCAT

back to miRNA file

``` r
df_miRNA <- fasta_to_df("data/annotations/mature_zma_U_to_T.fa")

df_miRNA$size <- nchar(df_miRNA$sequence)

df_miRNA$miR_family <- sub(".*(miR[0-9]+)[a-z]?.*", "\\1", df_miRNA$id)

df_miRNA %>% filter(sequence %in% common_query) %>% pull(miR_family) %>% unique()
```

## Cleaveland run on RISC-loaded rRFs

Focus on 20-24nt rDNA-mapped sRNAs also found in the TraPR dataset.

``` r
df_rRFs <- fasta_to_df("data/trapr/unitas/fasta/unitas.rRNA.fas")

cts_rRF_20_24nt_TraPR <- readRDS("data/srnaseq/cts_rRF_20_24nt_TraPR.Rds")
```

47,125 sequences. This a lot.

### RISC-loaded rRFs mapping cDNA with max 1 mismatch

try to reduce to keep only sequences mapping to cDNA

``` r
cts_rRF_20_24nt_TraPR <- readRDS("data/srnaseq/cts_rRF_20_24nt_TraPR.Rds")

# Export sequences as fasta
make_fasta(rownames(cts_rRF_20_24nt_TraPR), "data/srnaseq/rRF_20_24nt_TraPR.fa")
```

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data

seqkit stats rRF_20_24nt_TraPR.fa
file                  format  type  num_seqs    sum_len  min_len  avg_len  max_len
rRF_20_24nt_TraPR.fa  FASTA   DNA     47,125  1,038,131       20       22       24
```

``` bash

cd 

# Get cDNA sequences from B73 NAM5
wget https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa.gz
gunzip Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa.gz

module load gcc bowtie samtools

bowtie-build -f Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa cDNA_B73
# reads processed: 47125
# reads with at least one alignment: 18856 (40.01%)
# reads that failed to align: 28269 (59.99%)


# Using -n option
# n/--seedmms <int> max mismatches in seed (can be 0-3, default: -n 2)
bowtie -n 2 -x cDNA_B73 -S -f ../rRF_20_24nt_TraPR.fa  > /dev/null

# reads processed: 47125
# reads with at least one alignment: 18856 (40.01%)
# reads that failed to align: 28269 (59.99%)

# Using -v option
# -v <int>           report end-to-end hits w/ <=v mismatches; ignore qualities
bowtie -v 2 -x cDNA_B73 -S -f ../rRF_20_24nt_TraPR.fa > /dev/null

# reads processed: 47125
# reads with at least one alignment: 19306 (40.97%)
# reads that failed to align: 27819 (59.03%)

# Try with one mismatch
bowtie -n 1 -x cDNA_B73 -S -f ../rRF_20_24nt_TraPR.fa > /dev/null
# reads processed: 47125
# reads with at least one alignment: 16416 (34.84%)
# reads that failed to align: 30709 (65.16%)

bowtie -v 1 -x cDNA_B73 -S -f ../rRF_20_24nt_TraPR.fa  | samtools view -F 4 -b -o rRF_20_24nt_TraPR_1_mismatch.bam -
# reads processed: 47125
# reads with at least one alignment: 16416 (34.84%)
# reads that failed to align: 30709 (65.16%)

samtools view rRF_20_24nt_TraPR_1_mismatch.bam | cut -f1 > seq_id.txt

seqkit grep -f seq_id.txt ../rRF_20_24nt_TraPR.fa  > rRF_20_24nt_TraPR_cDNA_mapped.fa 

seqkit stats rRF_20_24nt_TraPR_cDNA_mapped.fa
file                              format  type  num_seqs  sum_len  min_len  avg_len  max_len
rRF_20_24nt_TraPR_cDNA_mapped.fa  FASTA   DNA     16,416  362,389       20     22.1       24
```

From 47,125 sequences, we end up with 16,416. Still many …

Restrict to 21 nt sequences with one mismatch max only

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data/cDNA_B73

seqkit seq -m 21 -M 21 rRF_20_24nt_TraPR_cDNA_mapped.fa > rRF_21nt_TraPR_cDNA_mapped.fa

seqkit stats rRF_21nt_TraPR_cDNA_mapped.fa
file                           format  type  num_seqs  sum_len  min_len  avg_len  max_len
rRF_21nt_TraPR_cDNA_mapped.fa  FASTA   DNA      3,439   72,219       21       21       21
```

3439 sequences. Way better!

Remap and check how many genes are mapped

``` bash

module load gcc bowtie samtools

bowtie -v 1 -x cDNA_B73 -S -f  rRF_21nt_TraPR_cDNA_mapped.fa | samtools view -F 4 -b -o rRF_21nt_TraPR_cDNA_mapped_1_mismatch.bam -

# reads processed: 3439
# reads with at least one alignment: 3439 (100.00%)
# reads that failed to align: 0 (0.00%)

# Check how many reads have a 3' end mismatch
python ~/SCRIPTS/diverse/find_3prime_mismatches.py rRF_21nt_TraPR_cDNA_mapped_1_mismatch.bam Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa --end 1

wc -l 3prime_mismatches.tsv
2078 3prime_mismatches.tsv

cut -f7,8 3prime_mismatches.tsv | sort | uniq -c | sort -r -k1
    435 T       A
    317 C       G
    282 G       C
    249 A       T
    177 C       A
    151 C       T
    143 G       T
    103 G       A
     99 T       G
     59 T       C
     41 A       C
     21 A       G
      1 ref_base        read_base


samtools view rRF_21nt_TraPR_cDNA_mapped_1_mismatch.bam | cut -f3 | cut -d_ -f1 | sort | uniq | wc -l
196

samtools view rRF_21nt_TraPR_cDNA_mapped_1_mismatch.bam | cut -f3 | cut -d_ -f1 | sort | uniq > geneID_196_targets.txt
```

196 genes mapped

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data/cDNA_B73

# Rerun script with corrected script
python ~/SCRIPTS/diverse/find_3prime_mismatches.py rRF_21nt_TraPR_cDNA_mapped_1_mismatch.bam Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.fa --end 1 --output rRF_21nt_TraPR_cDNA_mapped_1_mismatch.tsv

wc -l rRF_21nt_TraPR_cDNA_mapped_1_mismatch.tsv
997 rRF_21nt_TraPR_cDNA_mapped_1_mismatch.tsv

cut -f7,8 rRF_21nt_TraPR_cDNA_mapped_1_mismatch.tsv | sort | uniq -c | sort -r -k1
    196 G       A
    181 C       T
    113 G       T
    104 A       G
     84 C       A
     80 A       T
     60 T       C
     53 T       A
     40 C       G
     40 A       C
     29 G       C
     16 T       G
      1 ref_base        read_base
```

With corrected script, I have now 997/3439=29% of reads with 3’ end
mismatches. It is two times less than with the erroneous script but it
is still a lot of reads

#### GO 196 genes mapped by 21-nt rRFs

``` r
target_196_genes <- read.delim("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/geneID_196_targets.txt", header=F)

lp <- perform_GO(target_196_genes$V1)

lp[[1]]
lp[[2]]
lp[[3]]
```

#### Locations 196 genes

``` r
gene_info <- read.delim("data/annotations/gene.clean.bed", header=FALSE)
names(gene_info) <- c("chr","start","end","geneID")

length(levels(as.factor(gene_info$chr)))
# 190 => 10 chr + scaffold

annotation <- gene_info %>% dplyr::filter(geneID %in% target_196_genes$V1) %>% dplyr::select(geneID,chr,start,end)

chr <- rep(paste0("chr", 1:10), 1)

start <- rep("1",10)

end <- c("308452471", "243675191", "238017767", "250330460", "226353449",
"181357234", "185808916", "182411202", "163004744", "152435371")

centromere <- c("137652500","96730000","87245000","109920000",
"105270000","59037500","56967500","51440000","56332500","51735000")

chromoMap_file <- data.frame(chr, as.integer(start), as.integer(end), as.integer(centromere))


chromoMap(list(chromoMap_file),list(annotation))
```

62/196 are not on the 10 chr, so probably on Scaffolds.

### Parallel GSTAr runs

Change of script GSTAr.pl =\> GSTAr_v1.pl to create a more complex
unique job identifier to avoid concurrent GSTAr runs to use the same
temporary files. Run GSTAr independently of Cleaveland to generate all
hybrid possibilities, then feed a concatenated file combining all GSTAr
outputs combined into Cleaveland. Since RNAplex is the most
time-consuming part of the pipeline, splitting the input sRNAs for this
part is speeding up the process tremendously.

``` bash
# Old job ID function
#my $id_file = int(rand(10000));
# New job ID function
my $id_file = int(gettimeofday * 100000000);
```

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data/trimmed_fastq/cleaveland_run

cp /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data/cDNA_B73/rRF_21nt_TraPR_cDNA_mapped.fa .

# Split by 100 sequences each
seqkit split rRF_21nt_TraPR_cDNA_mapped.fa -s 100 -O rRF_21nt_fasta_files

cd rRF_21nt_fasta_files

rename "rRF_21nt_TraPR_cDNA_mapped." "" *fa

ll *fa | wc -l
35
```

I end up analysing 3439 sequences splitted in 35 fasta files.

``` bash

#!/bin/bash
#
#SBATCH --job-name=GSTAR_mapping
#SBATCH --mem=500M
#SBATCH --time=05:00:00
#SBATCH --partition=scc-cpu
#SBATCH --output=slurm/GSTAR_mapping.%A.%a.out
#SBATCH --error=slurm/GSTAR_mapping.%A.%a.err
#SBATCH --array=1-35

export PATH="$HOME/bin/CleaveLand4/GSTAr_v1-0:$PATH"

input_fasta=$(ls -1 rRF_21nt_fasta_files/*fa | sed -n ${SLURM_ARRAY_TASK_ID}p)
name_fasta=$(basename "$input_fasta")

perl ~/bin/CleaveLand4/GSTAr_v1-0/GSTAr_v1.pl -r 0.8 -t $input_fasta Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa > GSTAR_output/${name_fasta%.*}.gstar.txt 

mv $input_fasta fasta_processed
```

### Merge GSTAr output

Keep one header for all

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data/trimmed_fastq/cleaveland_run/GSTAR_output

head -n 8 part_001.gstar.txt >  header.txt

# Rename Queries with the unsplit fasta file
sed -i 's/rRF_21nt_fasta_files\/part_001.fa/rRF_21nt_TraPR_cDNA_mapped.fa/g' header.txt

# Then remove the first 8 lines of all output files
for i in part*.gstar.txt; do
  srun -p scc-cpu sed -i 1,8d $i &
done

# Concatenate all files
srun -p scc-cpu cat header.txt *.gstar.txt > concatenated_results.txt

mkdir ../analysis_rRF_21nt_TraPR_cDNA_mapped

mv concatenated_results.txt ../analysis_rRF_21nt_TraPR_cDNA_mapped/concatenated_results_rRF_21nt_TraPR_cDNA_mapped.txt
```

### Cleaveland run

Run the analysis on each degradome file

``` bash

\ls -1 *dd.txt > list_degradome_files.txt

#!/bin/bash
#
#SBATCH --job-name=Cleaveland
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --partition=scc-cpu
#SBATCH --output=slurm/%x-%j.out 
#SBATCH --error=slurm/%x-%j.err
#SBATCH --mail-type=END
#SBATCH --mail-user=johan.zicola@uni-goettingen.de

module load gcc/14.2.0 openmpi/5.0.6 bowtie samtools perl/5.40.0 r/4.5.2

export PATH="$HOME/bin/CleaveLand4/GSTAr_v1-0:$PATH"

while read degradome_file; do
  perl ~/bin/CleaveLand4/CleaveLand4_v1.pl \
  -g analysis_rRF_21nt_TraPR_cDNA_mapped/concatenated_results_rRF_21nt_TraPR_cDNA_mapped.txt \
  -d $degradome_file \
  -c 2 \
  -p 0.05 \
  -o analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_${degradome_file%%.*} -t > \
  analysis_rRF_21nt_TraPR_cDNA_mapped/results_rRF_21nt_${degradome_file%%.*}.txt
done < list_degradome_files.txt
```

Many R plots are generated and this take time. By adding the flag `-c 2`
(0-2 peak category) and `-p 0.05` (p-value \< 0.05), I’ll end up with
less plots to generate.

I can also add `-r 0.8` (MFE defaulf threshold = 0.65) =\> Actually
taken account only for the GSTAr part of the pipeline (here I already
used GSTAr output files with `-g`).

Matching GSTAr output to degradome takes about 125 Mb of ressource.
About 250 Mb to generate R plots.

### Import in R

Get a list of files

``` r
list_files <- c("results_rRF_21nt_B73.txt",
                "results_rRF_21nt_Mo17.txt",
                "results_rRF_21nt_B73xMo17.txt",
                "results_rRF_21nt_b131.txt",
                "results_rRF_21nt_b131xB73.txt")

list_cleaveland <- list()

for (i in 1:length(list_files)){
  list_cleaveland[[list_files[[i]]]] <- format_cleaveland_output(paste("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/",list_files[[i]],sep=""))
}

names(list_cleaveland) <- c("B73","Mo17","B73xMo17","b131","b131xB73")
```

### Overlap sRNAs

``` r
list_query_seq <- lapply(list_cleaveland, function(x) unique(x$query_seq))

length(unique(unlist(list_query_seq)))
```

135 sRNA unique sequences

``` r
venn_obj <- venn.diagram(
  x = list_query_seq,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

### Overlap with NA sRNAs

``` r
sig_sRNA_B73_Mo17_F1 <- read.delim("data/srnaseq/sig_sRNA_B73_Mo17_F1.txt")
# 8

unique_sRNAs <- unique(unlist(list_query_seq))
# 135

intersect(sig_sRNA_B73_Mo17_F1$geneID, unique_sRNAs)
```

None of the 8 NA rRFs are within the 135 21-nt rRFs found to overlap a
degradome peak.

### Nucleotide distribution

``` r
unique_sRNAs <- unique(unlist(list_query_seq))

plot_nucleotide_composition(unique_sRNAs)
```

![](images/nucleotide_composition_135_rRF_cleaveland.png)

### Expression rRFs

``` r
# Keep only B73, Mo17, and B73xMo17

df2 <- readRDS("data/srnaseq/df_35S_mapped_summary.Rds")

df3 <- df2 %>% filter(sequence %in% unique_sRNAs)

length(unique(df3$sequence))

df3 %>% filter(RPM_mean > 10) %>%
  ggplot(aes(x = pos, y = RPM_mean)) +
  geom_point(aes(colour=genotype),size = 1.5) +
  annotate("rect", xmin = 0, xmax = 1811, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2030, xmax = 2186, ymin = 0, ymax = 5000, alpha = 0.1) +
  annotate("rect", xmin = 2407, xmax = 5790, ymin = 0, ymax = 5000, alpha = 0.1) +
  theme_bw() +
  ylab("RPM") +
  xlab("Position 45S") +
  ggtitle("RPM 45S-mapped sRNAs") +
  theme(axis.text.x = element_text(color = "black"), axis.text.y = element_text(color = "black"), axis.ticks = element_line(color = "black")) +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_y_continuous(labels = scales::comma_format()) +
  scale_x_continuous(labels = scales::comma_format())
```

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")

df_RPM_long_rRF <- df_RPM_long %>% filter(sequence %in% unique_sRNAs) %>% group_by(sample, genotype) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df_RPM_long_mean  <- df_RPM_long_rRF %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')

df_RPM_long_mean <- reorder_samples(df_RPM_long_mean)


ggplot(df_RPM_long_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("") +
  ggtitle("rRF abundance") + 
   theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())+
    theme(axis.text.x = element_text(angle=45, hjust=1))
```

### Overlap genes

``` r
# How many genes targeted by the 135 sRNAs:
length(unique(unlist(lapply(list_cleaveland, function(x) unique(x$geneID)))))
#[1] 114

# Check overlap geneID
list_geneID <- lapply(list_cleaveland, function(x) unique(x$geneID))

venn_obj <- venn.diagram(
  x = list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

![](images/venn_target_rRF_21nt_cDNA_mapped.png)

10 genes are found targeted for all samples

Total number of genes targeted

``` r
length(unique(unlist(list_geneID)))
```

114 genes.

``` r
total=39091

res <- supertest(list_geneID, n=total)

plot(res, Layout="landscape", degree=2:5, sort.by="size", margin=c(0.5,5,1,2))
```

![](images/upSet_target_rRF_21nt_cDNA_mapped.png)

Find out the genes commonly targeted in the hybrids

### Check sRNAs targeting the 10 overlapping genes

``` r
intersect_all <- Reduce(intersect, list_geneID)

subset_list_cleaveland <- lapply(list_cleaveland, \(df) {
  df |> filter(geneID %in% intersect_all) |> pull(query_seq) |> unique()
})


union_query <- unique(unlist(subset_list_cleaveland))
# 19 sequences

intersect_query <- Reduce(intersect, subset_list_cleaveland)
# 4 sequences 
```

Only

### Overlap DMP 5%

``` r
list_bottom_DMP <- readRDS("data/rnaseq/list_bottom_DMP.Rds")
list_top_DMP <- readRDS("data/rnaseq/list_top_DMP.Rds")

# Create a list of genes
list_bottom_DMP_geneID <- lapply(list_bottom_DMP, names)
list_top_DMP_geneID <- lapply(list_top_DMP, names)

list_bottom_DMP_geneID_all <- unique(unlist(list_bottom_DMP_geneID))
list_top_DMP_geneID_all <- unique(unlist(list_top_DMP_geneID))

intersect_all <- Reduce(intersect, list_geneID)

length(intersect(list_top_DMP_geneID_all, intersect_all))
length(intersect(list_bottom_DMP_geneID_all, intersect_all))
```

Only 1/10 overlaps =\> Zm00001eb194350

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)
# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)
txi <- readRDS("data/rnaseq/txi.rds")
# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
colData = coldata,

plot_gene("Zm00001eb194350")
```

Plot on the DMP plot

``` r
dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

list_plots <- list()

for (i in 1:length(dmp_list)){
  list_plots[[i]] <- plot_DMP(dmp_list[i], list_highlight=c("Zm00001eb194350"), title=names(dmp_list[i]))
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 3)
```

### GO analysis all 114 target genes

``` r
list_all_genes <- unique(unlist(list_geneID))

lp <- perform_GO(list_all_genes)

lp[[1]]
lp[[2]]
lp[[3]]
```

### GO analysis overlap hybrids

``` r
# 18 overlapping genes between B73xMo17 and b131xB73

overlap_cross <- intersect(list_geneID$B73xMo17, list_geneID$b131xB73)

lp <- perform_GO(overlap_cross)

lp[[1]]
lp[[2]]
lp[[3]]
```

### GO analysis 10 genes found in all

``` r
# 10 genes found in all
intersect_all <- Reduce(intersect, list_geneID)

lp <- perform_GO(intersect_all)

lp[[1]]
lp[[2]]
lp[[3]]
```

### GO analysis genes found in b131xB73

``` r
list_geneID$b131xB73

lp <- perform_GO(list_geneID$b131xB73)

lp[[1]]
lp[[2]]
lp[[3]]
```

### Degradome plots for the 10 genes

Find back plots for these 10 genes

``` r
subset_list_cleaveland <- lapply(list_cleaveland, \(df) {
  df |> filter(geneID %in% intersect_all) |> pull(Tplot_file_path)
})

writeLines(unlist(subset_list_cleaveland))
```

``` bash
mkdir analysis_rRF_21nt_TraPR_cDNA_mapped/plots_10_genes_intersect
 
while read i; do cp $i analysis_rRF_21nt_TraPR_cDNA_mapped/plots_10_genes_intersect; done < list_plot_10_genes.txt
```

### rRFs found only in hybrids

``` r
rRF_21nt_TraPR_cDNA_mapped <- fasta_to_df("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/rRF_21nt_TraPR_cDNA_mapped.fa")

df_RPM_long_rRF <- df_RPM_long %>% filter(sequence %in% rRF_21nt_TraPR_cDNA_mapped$sequence) %>% filter(genotype %in% c("B73","Mo17","B73xMo17","b131","b131xB73")) %>% droplevels()

df_RPM_long_rRF_sum <- df_RPM_long_rRF %>% group_by(sample, genotype) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df_RPM_long_mean  <- df_RPM_long_rRF_sum %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')

df_RPM_long_mean <- reorder_samples(df_RPM_long_mean)


ggplot(df_RPM_long_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("") +
  ggtitle("rRF abundance") + 
   theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())+
    theme(axis.text.x = element_text(angle=45, hjust=1))
```

Identify rRFs present in hybrid but not in parent

``` r
rRF_21nt_TraPR_cDNA_mapped <- fasta_to_df("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/rRF_21nt_TraPR_cDNA_mapped.fa")

df_RPM_long_rRF <- df_RPM_long %>% filter(sequence %in% rRF_21nt_TraPR_cDNA_mapped$sequence) %>% filter(genotype %in% c("B73","Mo17","B73xMo17","b131","b131xB73")) %>% droplevels()

df_RPM_long_rRF_cross <- df_RPM_long_rRF %>% filter(genotype %in% c("B73xMo17", "b131xB73")) %>% filter(RPM>0) %>% droplevels()

df_RPM_long_rRF_parent <- df_RPM_long_rRF %>% filter(genotype %in% c("B73","Mo17","b131")) %>% filter(RPM>0) %>% droplevels()

diff_sRNA <- setdiff(df_RPM_long_rRF_cross$sequence, df_RPM_long_rRF_parent$sequence)
# 85

df_RPM_long_rRF_diff <- df_RPM_long_rRF %>% filter(sequence %in% diff_sRNA)
d

df_RPM_long_sum <- df_RPM_long_rRF_diff %>% filter(sequence %in% unique_sRNAs) %>% group_by(sample, genotype) %>% summarize(RPM_sum=sum(RPM), .groups='drop')

df_RPM_long_mean  <- df_RPM_long_sum %>% group_by(genotype) %>% 
  summarize(RPM_mean=sum(RPM_sum)/n(), nb_sequence=n(), sd=sd(RPM_sum), .groups='drop')

df_RPM_long_mean <- reorder_samples(df_RPM_long_mean)


ggplot(df_RPM_long_mean, aes(x = genotype, y = RPM_mean)) +
  geom_bar(stat = "identity", position=position_dodge()) +
  geom_errorbar(aes(ymin = RPM_mean - sd, ymax = RPM_mean + sd),
    width = .5,
    position = position_dodge(.9)
  ) +
  theme_bw() +
  ylab("RPM") +
  xlab("") +
  ggtitle("rRF abundance") + 
   theme(axis.text.x = element_text(color = "black"), 
        axis.text.y = element_text(color = "black"), 
        axis.ticks = element_line(color = "black")) + 
  theme(plot.title = element_text(hjust = 0.5)) + 
  scale_y_continuous(labels = scales::comma_format())+
    theme(axis.text.x = element_text(angle=45, hjust=1))
```

### Promising candidates

Based on Tplots

``` r
list_cleaveland_seq40965 <- lapply(list_cleaveland, \(df) {
  df |> filter(Query=="seq40965") 
})

list_cleaveland_seq40965$B73$target_seq
[1] "GACGCGCATGCGGCGGAAGA"


list_cleaveland$Mo17 %>% filter(Query=="seq432") %>% pull(target_seq)

list_cleaveland$Mo17 %>% filter(Query=="seq32048") %>% pull(target_seq)
```

### Expression of the genes

Check the expression of the genes found as potential cleavage target of
rRFs

### Filtering degradome files

I would remove all positions that have less than 3 reads to reduce
artifacts

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data/trimmed_fastq/cleaveland_run

# Remove all lines with a second column containing less than 3

awk 'NF < 2 || $2 >= 3' b131.trimmed.fa_dd.txt > output.txt

# Now I want to modify the header to keep an updated number of peaks

category_0=$(awk '$3=="0" {print}' output.txt | wc -l)
category_1=$(awk '$3=="1" {print}' output.txt | wc -l)
category_2=$(awk '$3=="2" {print}' output.txt | wc -l)
category_3=$(awk '$3=="3" {print}' output.txt | wc -l)
category_4=$(awk '$3=="4" {print}' output.txt | wc -l)


sed \
  -e "s/^# Category 0:.*/# Category 0:$category_0/" \
  -e "s/^# Category 1:.*/# Category 1:$category_1/" \
  -e "s/^# Category 2:.*/# Category 2:$category_2/" \
  -e "s/^# Category 3:.*/# Category 3:$category_3/" \
  -e "s/^# Category 4:.*/# Category 4:$category_4/" \
  output.txt > output2.txt


mv output2.txt output2.fa_dd.txt

mkdir test_degradome_3

module load gcc/14.2.0 openmpi/5.0.6 bowtie samtools perl/5.40.0 r/4.5.2

export PATH="$HOME/bin/CleaveLand4/GSTAr_v1-0:$PATH"

  perl ~/bin/CleaveLand4/CleaveLand4_v1.pl \
  -g analysis_rRF_21nt_TraPR_cDNA_mapped/concatenated_results_rRF_21nt_TraPR_cDNA_mapped.txt \
  -d output2.fa_dd.txt \
  -c 2 \
  -p 0.05 \
  -o test_degradome_3/degradome_plots -t > \
  test_degradome_3/results_rRF_21nt.txt
```

Done in \< 1 min

``` r
b131_test <- format_cleaveland_output("data/degradome/cleaveland_output/test_degradome_3/results_rRF_21nt.txt")
}

b131_original <- list_cleaveland$b131

# Check overlap

length(intersect(b131_test$geneID, b131_original$geneID))
```

``` r
summary(b131_original$DegradomePval)
summary(b131_test$DegradomePval)
```

## Rerun with 3’ trimmed reads

### 21-nt analysis

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data/

seqkit seq -m 21 -M 21 rRF_20_24nt_TraPR.fa > rRF_21_TraPR.fa

seqkit stats rRF_21_TraPR.fa
file             format  type  num_seqs  sum_len  min_len  avg_len  max_len
rRF_21_TraPR.fa  FASTA   DNA      9,773  205,233       21       21       21

module load apptainer

# Trimmed 3' end
app_shortcut="apptainer run /sw/container/bioinformatics/cutadapt-5.0.sif"

$app_shortcut cutadapt -u -1 -j 1 rRF_21_TraPR.fa > rRF_21_TraPR_3p_trimmed.fa

# Second possibility with seqkit subseq
#seqkit subseq -r 1:-2 rRF_21_22nt_TraPR.fa > rRF_21_22nt_TraPR.3p_trimmed.fa2

seqkit stats rRF_21_TraPR_3p_trimmed.fa
file                        format  type  num_seqs  sum_len  min_len  avg_len  max_len
rRF_21_TraPR_3p_trimmed.fa  FASTA   DNA      9,773  195,460       20       20       20
```

``` bash

module load bowtie samtools

bowtie -v 1 -x cDNA_B73/cDNA_B73 -S -f  rRF_21_TraPR_3p_trimmed.fa | samtools sort | samtools view -F 4 -b -o rRF_21_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam -

# reads processed: 9773
# reads with at least one alignment: 3695 (37.81%)
# reads that failed to align: 6078 (62.19%)

samtools index rRF_21_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam

# Number of seq
samtools view rRF_21_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam | cut -f1 | sort | uniq | wc -l
3695

# Number of genes
samtools view rRF_21_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam | cut -f3 | cut -d_ -f1 | sort | uniq | wc -l
229

samtools view rRF_21_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam | cut -f3 | cut -d_ -f1 | sort | uniq  > list_229_genes.txt
```

229 genes targeted by 3695 sequences

Retrieve sequences

``` bash
samtools view rRF_21_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam | cut -f1 | sort | uniq > seqid_3695.txt

seqkit grep -n -f seqid_3695.txt rRF_21_TraPR.fa > rRF_21_TraPR_3695.fa

seqkit stats rRF_21_TraPR_3695.fa
file                  format  type  num_seqs  sum_len  min_len  avg_len  max_len
rRF_21_TraPR_3695.fa  FASTA   DNA      3,695   77,595       21       21       21
```

Check which genes overlap with rDNA genes

``` bash

# Genes overlapping rDNA genes
comm -12 list_229_genes.txt /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/genes_overlapping_rDNA.bed  | wc -l
116

comm -12 list_229_genes.txt /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/genes_overlapping_rDNA.bed > list_116_genes.txt

# Genes not overlapping rDNA genes
comm -23 list_229_genes.txt /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/genes_overlapping_rDNA.bed | wc -l
113

comm -23 list_229_genes.txt /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/genes_overlapping_rDNA.bed  > list_113_genes.txt
```

116/229 genes are overlapping rRNA genes

Remove the 116 genes overlapping rRNA genes

``` bash

samtools view rRF_21_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam | grep -r -f list_113_genes.txt - | cut -f1 | sort | uniq > seqid_479.txt

# Only 479 sRNAs overlap the 113 genes not overlapping rDNA genes

seqkit grep -n -f seqid_479.txt rRF_21_TraPR.fa > rRF_21_TraPR_479.fa
```

### GO analysis all genes mapped (229)

``` r
list_229_genes <- read.table("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/list_229_genes.txt")

lp <- perform_GO(list_229_genes$V1)

lp[[1]]
lp[[2]]
lp[[3]]
```

### GO analysis genes not overlapping rDNA genes (113)

``` r
list_113_genes <- read.table("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/list_113_genes.txt")

lp <- perform_GO(list_113_genes$V1)

lp[[1]]
lp[[2]]
lp[[3]]
```

### GO analysis genes overlapping rDNA genes (116)

``` r
list_116_genes <- read.table("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/list_116_genes.txt")

lp <- perform_GO(list_116_genes$V1)

lp[[1]]
lp[[2]]
lp[[3]]
```

### Overlap with Cleaveland output

Get a list of files

``` r
list_files <- c("results_rRF_21nt_B73.txt",
                "results_rRF_21nt_Mo17.txt",
                "results_rRF_21nt_B73xMo17.txt",
                "results_rRF_21nt_b131.txt",
                "results_rRF_21nt_b131xB73.txt")

list_cleaveland <- list()

for (i in 1:length(list_files)){
  list_cleaveland[[list_files[[i]]]] <- format_cleaveland_output(paste("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/",list_files[[i]],sep=""))
}

names(list_cleaveland) <- c("B73","Mo17","B73xMo17","b131","b131xB73")

list_query_seq <- lapply(list_cleaveland, function(x) unique(x$query_seq))

length(unique(unlist(list_query_seq)))

sRNA_cleaveland <- unique(unlist(list_query_seq))
```

135 unique sRNAs

``` r
rRF_21_TraPR_479 <- fasta_to_df("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/rRF_21_TraPR_479.fa")

length(intersect(sRNA_cleaveland, rRF_21_TraPR_479$sequence))
```

27 sRNAs found in Cleaveland analysis

Check genes targeted

``` r
genes_targeted <- list_query_seq <- lapply(list_cleaveland, function(x) unique(x$geneID))

genes_targeted <- unique(unlist(genes_targeted))
# 114

writeLines(intersect(list_113_genes$V1, genes_targeted))
```

6 genes overlapping

Zm00001eb228540 Zm00001eb141600 Zm00001eb347050 Zm00001eb275880
Zm00001eb371590 Zm00001eb432000

Get plot for these 6 genes

``` r
list_6_genes <- intersect(list_113_genes$V1, genes_targeted)


list_cleaveland_sub <- lapply(list_cleaveland, \(df) {
  df |> filter(geneID %in% list_6_genes)
})

list_plots <- lapply(list_cleaveland_sub, \(df) {
  df |> pull(Tplot_file_path)
})

writeLines(unlist(list_plots))
```

analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_B73/seq15527_Zm00001eb228540_T001_1866_TPlot.pdf
analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_Mo17/seq37629_Zm00001eb141600_T001_560_TPlot.pdf
analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_Mo17/seq27620_Zm00001eb347050_T001_362_TPlot.pdf
analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_b131/seq3000_Zm00001eb228540_T001_1865_TPlot.pdf
analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_b131/seq15527_Zm00001eb228540_T001_1866_TPlot.pdf
analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_b131/seq25109_Zm00001eb275880_T001_2029_TPlot.pdf
analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_b131xB73/seq37851_Zm00001eb371590_T001_380_TPlot.pdf
analysis_rRF_21nt_TraPR_cDNA_mapped/degradome_plots_b131xB73/seq14824_Zm00001eb432000_T001_2030_TPlot.pd

``` bash

while read i; do cp -p $i plots_6_genes_intersect/${RANDOM}.pdf; done < list_plot_6_genes.txt
```

List of sRNAs

``` r
list_query_seq <- lapply(list_cleaveland_sub, \(df) {
  df |> pull(query_seq)
})

length(unlist(list_query_seq))

writeLines(unlist(list_query_seq))
```

CAAGGAAGTTGGTGAACTGAT TATTTATAGGCACAGGACGCA GAACAGGTATCTTCGGACTCT
AAGGAAGTTGGTGAACTGATG CAAGGAAGTTGGTGAACTGAT CTATTTATAGGCACAGGACGT
TCACGAACTCATCACAGCATC ATTTATAGACGCGGGACGCAG

``` r
list_cleaveland_sub2 <- lapply(list_cleaveland, \(df) {
  df |> filter(Query %in% rRF_21_TraPR_479$id)
})

list_plots <- lapply(list_cleaveland_sub2, \(df) {
  df |> pull(Tplot_file_path)
})

writeLines(unlist(list_plots))
```

### DMP values 6 genes

Check DMP of the 6 genes

``` r
dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

list_plots <- list()

for (i in 1:length(dmp_list)){
  list_plots[[i]] <- plot_DMP(dmp_list[i], list_highlight=list_6_genes, title=names(dmp_list[i]))
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 3)
```

### Expression of the 6 genes

``` r
plot_gene("Zm00001eb228540")
plot_gene("Zm00001eb141600")
plot_gene("Zm00001eb347050")
plot_gene("Zm00001eb275880")
plot_gene("Zm00001eb371590")
plot_gene("Zm00001eb432000")
```

### Expression of the 8 rRFs

``` r
plot_srna_expression("CAAGGAAGTTGGTGAACTGAT")
plot_srna_expression("TATTTATAGGCACAGGACGCA")
plot_srna_expression("GAACAGGTATCTTCGGACTCT")
plot_srna_expression("AAGGAAGTTGGTGAACTGATG")
plot_srna_expression("CAAGGAAGTTGGTGAACTGAT")
plot_srna_expression("CTATTTATAGGCACAGGACGT")
plot_srna_expression("TCACGAACTCATCACAGCATC")
plot_srna_expression("ATTTATAGACGCGGGACGCAG")
```

\##21-22-nt analysis

``` bash

cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/trapr_data/

seqkit seq -m 21 -M 22 rRF_20_24nt_TraPR.fa > rRF_21_22nt_TraPR.fa

seqkit stats rRF_21_22nt_TraPR.fa
file                  format  type  num_seqs  sum_len  min_len  avg_len  max_len
rRF_21_22nt_TraPR.fa  FASTA   DNA     20,286  436,519       21     21.5       22

# Trimmed 3' end
app_shortcut="apptainer run /sw/container/bioinformatics/cutadapt-5.0.sif"

$app_shortcut cutadapt -u -1 -j 1 rRF_21_22nt_TraPR.fa > rRF_21_22nt_TraPR.3p_trimmed.fa

# Second possibility with seqkit subseq
seqkit subseq -r 1:-2 rRF_21_22nt_TraPR.fa > rRF_21_22nt_TraPR.3p_trimmed.fa2

seqkit stats rRF_21_22nt_TraPR.3p_trimmed.fa*
processed files:  2 / 2 [======================================] ETA: 0s. done
file                              format  type  num_seqs  sum_len  min_len  avg_len  max_len
rRF_21_22nt_TraPR.3p_trimmed.fa   FASTA   DNA     20,286  416,233       20     20.5       21
rRF_21_22nt_TraPR.3p_trimmed.fa2  FASTA   DNA     20,286  416,233       20     20.5       21
```

``` bash

module load bowtie samtools

bowtie -v 1 -x cDNA_B73/cDNA_B73 -S -f  rRF_21_22nt_TraPR.3p_trimmed.fa | samtools view -F 4 -b -o rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam -

# reads processed: 20286
# reads with at least one alignment: 7497 (36.96%)
# reads that failed to align: 12789 (63.04%)

samtools sort rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam -o rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.bam

samtools index rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.bam

samtools view rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam | cut -f1 | sort | uniq | wc -l
7497
```

``` bash

samtools view rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam | cut -f3 | sort | uniq -c | sort -r | head
   2703 Zm00001eb435850_T001
    417 Zm00001eb262130_T001
    225 Zm00001eb263940_T001
    224 Zm00001eb439260_T001
    218 Zm00001eb439550_T001
    199 Zm00001eb436560_T001
    186 Zm00001eb438200_T001
    163 Zm00001eb436930_T001
    152 Zm00001eb441190_T001

samtools view rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.bam | cut -f3 | cut -d_ -f1 | sort | uniq > target_genes_329.txt
# 329
```

Most of these genes are overlapping rDNA sequences.

### Exclude genes that overlap with rRNA annotations

``` bash

# rDNA annotation
gff_rDNA="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/B73_NAM5/B73_NAM5_rRNA.gff"

# Genes to remove
bed_genes="/mnt/ceph-hdd/projects/scc_uanp_scholten/data/databases/genomes/B73_NAM5/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gene.bed"

module load bedtools2

bedtools intersect -a $gff_rDNA $bed_genes
401

bedtools intersect -a $gff_rDNA -b $bed_genes |  cut -f1 | sort | uniq -c | sort -r

118 chr6
     15 scaf_48
     13 scaf_82
     12 scaf_114
     11 scaf_107
     10 scaf_88
     10 scaf_181
      9 scaf_77
      9 scaf_258
      9 scaf_228
      9 scaf_214
      8 scaf_224
      8 scaf_219
      8 scaf_139
      8 scaf_126
      7 scaf_348
      7 scaf_298
      7 scaf_246
      7 scaf_229
      7 scaf_223
      7 scaf_194
      6 scaf_412
      6 scaf_398
      6 scaf_275
      6 scaf_237
      5 scaf_461
      5 scaf_362
      5 scaf_357
      5 scaf_273
      5 scaf_259
      5 scaf_174
      4 scaf_604
      4 scaf_585
      4 scaf_463
      4 scaf_332
      4 scaf_300
      4 scaf_241
      3 scaf_666
      3 scaf_370
      3 scaf_350
      3 scaf_183
      3 chr1
      2 scaf_692
      2 scaf_623
      2 scaf_538
      2 scaf_443
      1 chr10


bedtools intersect -a $gff_rDNA -b $bed_genes -wb |  cut -f19 | cut -d';' -f1 | cut -d'=' -f2 | sort | uniq > genes_overlapping_rDNA.bed

/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/genes_overlapping_rDNA.bed
```

396 genes overlapping rRNA

``` bash


samtools view rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.bam > rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.sam

rDNA_genes="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/rdna_annotation/genes_overlapping_rDNA.bed"

comm -12 target_genes.txt $rDNA_genes  | wc -l
177

grep -v -f $rDNA_genes rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.sam > rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.without_genes_overlapping_rDNA.sam

grep -f $rDNA_genes rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.sam > rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.only_genes_overlapping_rDNA.sam

wc -l rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.sam rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.without_genes_overlapping_rDNA.sam rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.only_genes_overlapping_rDNA.sam
   7497 rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.sam
   1196 rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.without_genes_overlapping_rDNA.sam
   6301 rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.only_genes_overlapping_rDNA.sam

cut -f1 rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.without_genes_overlapping_rDNA.sam | sort | uniq | wc -l
1196

cut -f3 rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.without_genes_overlapping_rDNA.sam |  cut -d_ -f1| sort | uniq | wc -l
152

cut -f1 rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.only_genes_overlapping_rDNA.sam | sort | uniq | wc -l
6301

cut -f3 rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.only_genes_overlapping_rDNA.sam | cut -d_ -f1 | sort | uniq | wc -l
177


# Remove reads mapping to the rDNA genes
```

Get sequences of the 1196 sRNAs mapping to the 152 genes

``` bash

cut -f1 rRF_21_22nt_TraPR_3p_trimmed_cDNA_mapped_1_mismatch.sorted.without_genes_overlapping_rDNA.sam | sort | uniq  > seqid_1196.txt

seqkit grep -n -f seqid_1196.txt rRF_21_22nt_TraPR.fa > rRF_21_22nt_TraPR_1196.fa
```

``` r
rRF_21_22nt_TraPR_1196 <- fasta_to_df("data/degradome/cleaveland_output/rRF_21_22nt_TraPR_1196.fa")
```

``` r
genes_overlapping_rDNA <- read.table("data/annotations/genes_overlapping_rDNA.bed", quote="\"", comment.char="")

# Check how many left then
genes_target_21_22nt <- read.table("data/degradome/cleaveland_output/target_genes_329.txt", quote="\"", comment.char="")

length(intersect(genes_overlapping_rDNA$V1,genes_target_21_22nt$V1))
```

177/329 genes are overlapping rDNA genes

``` r
genes_target_21_22nt_wo_rDNA <- setdiff(genes_target_21_22nt$V1,genes_overlapping_rDNA$V1)
```

152 genes not overlapping with rDNA genes

``` r
lp <- perform_GO(genes_target_21_22nt_wo_rDNA)

lp[[1]]
lp[[2]]
lp[[3]]
```

### Overlap with cleaveland cut

``` r
list_files <- c("results_rRF_21nt_B73.txt",
                "results_rRF_21nt_Mo17.txt",
                "results_rRF_21nt_B73xMo17.txt",
                "results_rRF_21nt_b131.txt",
                "results_rRF_21nt_b131xB73.txt")

list_cleaveland <- list()

for (i in 1:length(list_files)){
  list_cleaveland[[list_files[[i]]]] <- format_cleaveland_output(paste("data/degradome/cleaveland_output/analysis_rRF_21nt_TraPR_cDNA_mapped/",list_files[[i]],sep=""))
}

names(list_cleaveland) <- c("B73","Mo17","B73xMo17","b131","b131xB73")

# Get all hits relative to the 1196 sRNAs

list_cleaveland_sub <- lapply(list_cleaveland, \(df) {
  df |> filter(query_seq %in% rRF_21_22nt_TraPR_1196$sequence)
})

# Check 
```

``` r
length(unique(unlist(lapply(list_cleaveland_sub, function(x) unique(x$geneID)))))
# 26

# Check overlap geneID
list_geneID <- lapply(list_cleaveland_sub, function(x) unique(x$geneID))

venn_obj <- venn.diagram(
  x = list_geneID,
  filename = NULL,
  fill = c("#3a86d4", "#f4a259", "#5fad56", "#d6584f","red"),
  alpha = 0.5, lty = "blank",
  cex = 0.9,
  cat.cex = 0.9, cat.fontface = "bold"
)

grid.newpage()
grid.draw(venn_obj)
```

GO on the 26 genes

``` r
list_geneID <- unique(unlist(lapply(list_cleaveland_sub, function(x) unique(x$geneID))))

lp <- perform_GO(list_geneID)

lp[[1]]
lp[[2]]
lp[[3]]
```

Check expression of these 26 genes

``` r
# Upload the coldata file for all experiment
coldata <- read.table ("data/rnaseq/coldata_all.txt", header=T)

# Convert variables as factor
coldata[] <- lapply(coldata, as.factor)

txi <- readRDS("data/rnaseq/txi.rds")

# Create a DESeq2 matrix
dds <- DESeqDataSetFromTximport(txi,
                  colData = coldata,
                  design = ~ 1)

lapply(list_geneID, plot_gene)
```

Extract plots for these 26 genes

``` r
list_plots <- lapply(list_cleaveland_sub, \(df) {
  df |> pull(Tplot_file_path)
})

writeLines(unlist(list_plots))
```

One plot looks nice =\> Zm00001eb243270_T001_Q=seq40965_S=599 \>seq40965

TCTTCCGCTGCTCTGCGCGTC

``` r
plot_gene("Zm00001eb243270")
```

Plot sRNA expression

``` r
df_RPM_long <- readRDS("data/srnaseq/df_RPM_long.Rds")

plot_srna_expression("TCTTCCGCTGCTCTGCGCGTC")
```

### Any overlap with the DMP genes?

``` r
list_geneID


list_top_DMP <- readRDS("data/rnaseq/list_top_DMP.Rds")
list_bottom_DMP <- readRDS("data/rnaseq/list_bottom_DMP.Rds")

# Create a list of genes
list_top_DMP_geneID <- lapply(list_top_DMP, names)
overlap_17 <- Reduce(intersect, list_top_DMP_geneID[3:6])

# Create a list of genes
list_bottom_DMP_geneID <- lapply(list_bottom_DMP, names)
overlap_27 <- Reduce(intersect, list_bottom_DMP_geneID[3:6])

intersect(list_geneID, overlap_17)
intersect(list_geneID, overlap_27)
```

0 overlap

Check where are these 26 genes on the DMP

``` r
list_26 <- unique(unlist(list_geneID))
```

``` r
dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

list_plots <- list()

for (i in 1:length(dmp_list)){
  list_plots[[i]] <- plot_DMP(dmp_list[i], list_highlight=list_26, title=names(dmp_list[i]))
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 3)
```

Some genes have very low DMP value in some plots, let’s find them

``` r
dmp_list_subset_26 <- lapply(dmp_list, function(x) x[list_26])
```

Zm00001eb106990 has has the lowest value in b131xB73

``` r
list_plots <- list()

for (i in 1:length(dmp_list)){
  list_plots[[i]] <- plot_DMP(dmp_list[i], list_highlight="Zm00001eb106990", title=names(dmp_list[i]))
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 3)
```

Check expression

``` r
plot_gene("Zm00001eb106990")
```

Check the 3 overlapping

``` r
list_3_genes <- Reduce(intersect, list_geneID)
[1] "Zm00001eb173790" "Zm00001eb249110" "Zm00001eb261430"

dmp_list <- readRDS("data/rnaseq/dmp_list.Rds")

list_plots <- list()

for (i in 1:length(dmp_list)){
  list_plots[[i]] <- plot_DMP(dmp_list[i], list_highlight=list_3_genes, title=names(dmp_list[i]))
}

combined <- wrap_plots(list_plots, ncol = 2, nrow = 3)
```

### Check expression of most expressed rRFs

``` r
rRF_21_22nt_TraPR_1196 <- fasta_to_df("data/degradome/cleaveland_output/rRF_21_22nt_TraPR_1196.fa")

df_RPM_long_rRF_21_22nt <- df_RPM_long %>% filter(sequence %in% rRF_21_22nt_TraPR_1196$sequence) %>% droplevels()

list_rRF_21_22nt <- df_RPM_long_rRF_21_22nt %>% arrange(desc(RPM)) %>% head(100) %>% pull(sequence) %>% unique() 

writeLines(as.character(list_rRF_21_22nt))
```

TTACCCGACTAAGGAAAAGACT CCCGACTAAGGAAAAGACTCTC TAAGGAAAAGACTCTCAAGGGT
CAAGGAAGTTGGTGAACTGATG CTAAGGAAAAGACTCTCAAGGG CCGACTAAGGAAAAGACTCTC
CCCGACTAAGGAAAAGACTCT ACAACCTGGCGAACTGAAACA TATGTCGTGTGATTGGAGATCC
CCGACTAAGGAAAAGACTCTCA TCTACATCGAGACGTCTTCTGC CTCGATGTAGACGAACGCGTCG
AAGGAAAAGACTCTCAAGGGT AAGGAAAAGACTCTCAAGGGTA AAGGAAGTTGGTGAACTGATG
TATGTCGTGTGATTGGAGATCT

``` r
list_plots <- list()

for (i in 1:length(list_rRF_21_22nt)){
  list_plots[[i]] <- plot_srna_expression(as.character(list_rRF_21_22nt[[i]]))
}
```

``` r
plot_srna_expression("CGACACGACTCTCGGCAACGG")
plot_srna_expression("CGACACGACTCTCGGCAACG")
plot_srna_expression("CTTGGATTTATGAAAGACGAACA")
plot_srna_expression("CGACACGACTCTCGGCAACGGA")
```

### Heatmap

``` r
# Import the cts matrix (not gene name is now the row name => required)
cts <- readRDS("data/srnaseq/cts_no_b131xB73_rep1.Rds")

# Upload the coldata file
coldata <- readRDS("data/srnaseq/coldata_no_b131xB73_rep1.Rds")

### Check that sample names match in both files
all(colnames(cts) == coldata$sample)

idx <- rownames(cts) %in% rRF_21_22nt_TraPR_1196$sequence

cts_sub <- cts[idx,]

dds <- DESeqDataSetFromMatrix(countData = cts_sub,
                              colData = coldata,
                              design= ~NOR)
# Likelihood ratio test
dds <- DESeq(dds)
res <- results(dds)

keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep, ]

# Variance stabilizing transformation
vsd <- varianceStabilizingTransformation (dds, blind = FALSE)
vsd_mat <- assay(vsd)


# Filter significant genes (padj < 0.05)
sig_genes <- subset(res, padj < 0.05)

mat <- counts(dds, normalized=T)

# Keep only genes with som expression (otherwise, scaling will results in NaN)
mat_cleaned <- mat[rowSums(mat) != 0,]
 

# Transpose and z-scaled
mat.z <- t(apply(mat_cleaned, 1, scale))
colnames(mat.z) <- coldata$sample

Heatmap(mat.z, cluster_rows = T, cluster_columns = T, 
        column_labels = colnames(mat.z), name = "Z-score")
```

### Check expression of miRNA

``` r
df_RPM_long_miRNA <- df_RPM_long %>% filter(sequence %in% df_miRNA$sequence) %>% droplevels()


list_miRNA <- df_RPM_long_miRNA %>% arrange(desc(RPM)) %>% head(100) %>% pull(sequence) %>% unique() 

writeLines(as.character(list_miRNA))
TTTGGATTGAAGGGAGCTCTG
TCGGACCAGGCTTCATTCCCC
TGACAGAAGAGAGTGAGCAC
TCGGACCAGGCTTCAATCCCT
TGAAGCTGCCAGCATGATCTG

plot_srna_expression("TTTGGATTGAAGGGAGCTCTG")
plot_srna_expression("TCGGACCAGGCTTCATTCCCC")
plot_srna_expression("TGACAGAAGAGAGTGAGCAC")
plot_srna_expression("TCGGACCAGGCTTCAATCCCT")
plot_srna_expression("TGAAGCTGCCAGCATGATCTG")
```

## Cleaveland random subset

Take randomly 3439 21-nt sRNAs from cDNA mapped sRNAs and run cleaveland

``` bash
cd /mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/srnaseq


module load bowtie samtools

index="/mnt/ceph-hdd/workspaces/ws/scc_uanp_scholten/u14929-nor_nil_project/degradome_data/trimmed_fastq/cleaveland_run/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.cdna.longest_isoforms.fa"

bowtie -v 1 -x cDNA_B73 -S -f ../rRF_20_24nt_TraPR.fa  | samtools view -F 4 -b -o rRF_20_24nt_TraPR_1_mismatch.bam -
```

# Authors

- **Johan Zicola** - [johanzi](https://github.com/johanzi)
- **Marion Pitz** - [mpitz123](https://github.com/mpitz123)

# License

This project is licensed under the MIT License - see the
[LICENSE](LICENSE) file for details
