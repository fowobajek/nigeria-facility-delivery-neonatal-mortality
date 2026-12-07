#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
stages <- c('check','prepare','primary','benchmark','all','imputation')
if (length(args)!=1L || !args %in% stages) stop('Usage: Rscript --vanilla run.R ',paste(stages,collapse='|'))
stage <- args[1]
BASE <- normalizePath('.')
if (!file.exists(file.path(BASE,'R','sap07_causal.R'))) stop('Run from the root of this repository.')
PROFILE <- Sys.getenv('ML_PROFILE','full')
stopifnot(PROFILE %in% c('full','integration'))
CORES <- as.integer(Sys.getenv('ML_CORES','3'))
stopifnot(length(CORES)==1L, is.finite(CORES), CORES>=1L)
YEARS <- c(2008,2013,2018,2024)
SEED <- 20261117L
set.seed(SEED)
B_CAUSAL <- if (PROFILE=='full') 1000L else 2L
B_REFIT <- if (PROFILE=='full') 200L else 2L
OUT <- file.path(BASE,'output',PROFILE)
suppressPackageStartupMessages({library(data.table); library(haven); library(ggplot2)})
data.table::setDTthreads(CORES)
theme_set(theme_bw(base_size=11)+theme(panel.grid.minor=element_blank(),plot.title=element_text(face='bold'),legend.position='bottom'))
modules <- c('helpers','births','models','reporting','06_diagrams','11_sap7_inputs','11_sap7_safeguards',
             '14_sap7_review','14_sap7_secondary','extensions/causal_policy','extensions/causal_imputation',
             'extensions/parametric_gcomp','sap07_causal','input')
for (module in modules) source(file.path(BASE,'R',paste0(module,'.R')))
if (stage=='check') {
  source(file.path(BASE,'tests','test_benchmark.R'))
  source(file.path(BASE,'tests','test_primary.R'))
  quit(save='no',status=0L)
}
for (path in c(file.path(BASE,'cache'),file.path(OUT,'sap7'))) dir.create(path,recursive=TRUE,showWarnings=FALSE)
if (stage=='prepare') {
  prepare_inputs()
} else if (stage=='benchmark') {
  run_parametric_gcomp_extension()
} else if (stage=='imputation') {
  run_causal_imputation_extension()
} else {
  BOUNDARIES <- load_boundaries()
  if (stage=='all' && !length(BOUNDARIES)) stop('Set DHS_BOUNDARY_DIR to reproduce the state maps and exploratory allocation analysis.')
  run_sap7(primary_only=stage=='primary')
  if (stage=='all') {
    status <- fread(file.path(OUT,'sap7','status.csv'))$status
    if (status=='executed_secondary_incomplete') quit(save='no',status=2L)
  }
}
