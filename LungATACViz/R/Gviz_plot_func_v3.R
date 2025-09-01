#' Create Gviz plot
#'
#' This function creates a Gviz plot with a specific chrosome, a SNP position, a window size, and track names.
#' Users not only download Gviz plots around our candidate SNPs in the Shiny app by running Run_Gviz_Shiny_app()
#' but also use Gviz_plot() to generate Gviz plots in any regions with interesting data tracks in any order.
#'
#'@param chr a character value, chromosome (e.g. "chr1" represents chromosome 1).
#'@param rsLoc a numeric value, SNP position on the given chromosome.
#'@param window a numeric value, the window size of a Gviz plot.
#'@param tracks a character vector, the track names from the Shiny app using Run_Gviz_Shiny_app() function.
#' LungATACViz::track_names contains all available track names. (Note: gtrack: chromosomes and
#' GenomeAxis; ucscGenes: ncbiRefSeq).
#'
#' @examples
#' # Show all available track names
#' data(track_names)
#' track_names
#' pdf("my_Gviz_plot.pdf", width = 12, height = 20)
#' Gviz_plot("chr1", 218689155, 1000000, tracks = c("gtrack", "LF_1_1", "LF_1_1_MACS2", "COPD_GWAS", "DeltaSVM_LF", "ucscGenes"))
#' dev.off()
#'
#' @export
Gviz_plot <- function(chr, rsLoc, window, tracks){
  cwd <- getwd()
  setwd(system.file(package = "LungATACViz"))

  gtrack <- readRDS(system.file("RDS/gtrack.rds", package = "LungATACViz"))

  itrack <- readRDS(system.file(paste0("RDS/IdeogramTrack/itrack_",chr,".rds"), package = "LungATACViz"))

  ucscGenes <- readRDS(system.file(paste0("RDS/ucscGenes/ucscGenes2_",chr,".rds"), package = "LungATACViz"))

  # change track names "16HBE" to "HBE"
  tracks[grep("16HBE",tracks)] <- sub("^16", "",tracks[grep("16HBE",tracks)])

  # ATAC peaks MACS2
  ## 16HBE
  HBE_F1_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/16HBE_F1_1_MACS2_",chr,".rds"), package = "LungATACViz"))
  HBE_F1_2_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/16HBE_F1_2_MACS2_",chr,".rds"), package = "LungATACViz"))
  HBE_O1_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/16HBE_O1_1_MACS2_",chr,".rds"), package = "LungATACViz"))
  HBE_O1_2_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/16HBE_O1_2_MACS2_",chr,".rds"), package = "LungATACViz"))
  ## NHBE
  NHBE_1_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/NHBE_1_1_MACS2_",chr,".rds"), package = "LungATACViz"))
  NHBE_1_2_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/NHBE_1_2_MACS2_",chr,".rds"), package = "LungATACViz"))
  ## SAEC
  SAEC_1_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/SAEC_1_1_MACS2_",chr,".rds"), package = "LungATACViz"))
  SAEC_1_2_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/SAEC_1_2_MACS2_",chr,".rds"), package = "LungATACViz"))
  SAEC_2_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/SAEC_2_1_MACS2_",chr,".rds"), package = "LungATACViz"))
  SAEC_2_2_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/SAEC_2_2_MACS2_",chr,".rds"), package = "LungATACViz"))
  ## LF
  LF_1_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/LF_1_1_MACS2_",chr,".rds"), package = "LungATACViz"))
  ## ATII
  ATII_1_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/ATII_1_1_MACS2_",chr,".rds"), package = "LungATACViz"))
  ATII_2_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/ATII_2_1_MACS2_",chr,".rds"), package = "LungATACViz"))
  ATII_3_1_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_peaks_MACS2/ATII_3_1_MACS2_",chr,".rds"), package = "LungATACViz"))



  # ATAC merged peaks MACS2
  HBE_merged_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_merged_peaks_MACS2/16HBE_merged_MACS2_",chr,".rds"), package = "LungATACViz"))
  NHBE_merged_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_merged_peaks_MACS2/NHBE_merged_MACS2_",chr,".rds"), package = "LungATACViz"))
  SAEC_merged_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_merged_peaks_MACS2/SAEC_merged_MACS2_",chr,".rds"), package = "LungATACViz"))
  # LF only has one sample, no merge
  ATII_merged_MACS2 <- readRDS(system.file(paste0("RDS/ATAC_merged_peaks_MACS2/ATII_merged_MACS2_",chr,".rds"), package = "LungATACViz"))


  # ATAC peaks ZINBA
  ## 16HBE
  HBE_F1_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/16HBE_F1_1_ZINBA_",chr,".rds"), package = "LungATACViz"))
  HBE_F1_2_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/16HBE_F1_2_ZINBA_",chr,".rds"), package = "LungATACViz"))
  HBE_O1_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/16HBE_O1_1_ZINBA_",chr,".rds"), package = "LungATACViz"))
  HBE_O1_2_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/16HBE_O1_2_ZINBA_",chr,".rds"), package = "LungATACViz"))
  ## NHBE
  NHBE_1_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/NHBE_1_1_ZINBA_",chr,".rds"), package = "LungATACViz"))
  NHBE_1_2_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/NHBE_1_2_ZINBA_",chr,".rds"), package = "LungATACViz"))
  ## SAEC
  SAEC_1_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/SAEC_1_1_ZINBA_",chr,".rds"), package = "LungATACViz"))
  SAEC_1_2_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/SAEC_1_2_ZINBA_",chr,".rds"), package = "LungATACViz"))
  SAEC_2_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/SAEC_2_1_ZINBA_",chr,".rds"), package = "LungATACViz"))
  SAEC_2_2_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/SAEC_2_2_ZINBA_",chr,".rds"), package = "LungATACViz"))
  ## LF
  LF_1_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/LF_1_1_ZINBA_",chr,".rds"), package = "LungATACViz"))
  ## ATII
  ATII_1_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/ATII_1_1_ZINBA_",chr,".rds"), package = "LungATACViz"))
  ATII_2_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/ATII_2_1_ZINBA_",chr,".rds"), package = "LungATACViz"))
  ATII_3_1_ZINBA <- readRDS(system.file(paste0("RDS/ATAC_peaks_Zinba/ATII_3_1_ZINBA_",chr,".rds"), package = "LungATACViz"))



  # ATAC raw
  ## 16HBE
  HBE_F1_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/16HBE_F1_1_",chr,".rds"), package = "LungATACViz"))
  HBE_F1_2 <- readRDS(system.file(paste0("RDS/ATAC_raw/16HBE_F1_2_",chr,".rds"), package = "LungATACViz"))
  HBE_O1_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/16HBE_O1_1_",chr,".rds"), package = "LungATACViz"))
  HBE_O1_2 <- readRDS(system.file(paste0("RDS/ATAC_raw/16HBE_O1_2_",chr,".rds"), package = "LungATACViz"))
  ## NHBE
  NHBE_1_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/NHBE_1_1_",chr,".rds"), package = "LungATACViz"))
  NHBE_1_2 <- readRDS(system.file(paste0("RDS/ATAC_raw/NHBE_1_2_",chr,".rds"), package = "LungATACViz"))
  ## SAEC
  SAEC_1_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/SAEC_1_1_",chr,".rds"), package = "LungATACViz"))
  SAEC_1_2 <- readRDS(system.file(paste0("RDS/ATAC_raw/SAEC_1_2_",chr,".rds"), package = "LungATACViz"))
  SAEC_2_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/SAEC_2_1_",chr,".rds"), package = "LungATACViz"))
  SAEC_2_2 <- readRDS(system.file(paste0("RDS/ATAC_raw/SAEC_2_2_",chr,".rds"), package = "LungATACViz"))
  ## LF
  LF_1_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/LF_1_1_",chr,".rds"), package = "LungATACViz"))
  ## ATII
  ATII_1_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/ATII_1_1_",chr,".rds"), package = "LungATACViz"))
  ATII_2_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/ATII_2_1_",chr,".rds"), package = "LungATACViz"))
  ATII_3_1 <- readRDS(system.file(paste0("RDS/ATAC_raw/ATII_3_1_",chr,".rds"), package = "LungATACViz"))



  # ATAC raw merged_avg
  HBE_merged_avg <- readRDS(system.file(paste0("RDS/ATAC_raw/16HBE_OMNI_merged_avg_",chr,".rds"), package = "LungATACViz"))
  NHBE_merged_avg <- readRDS(system.file(paste0("RDS/ATAC_raw/NHBE_merged_avg_",chr,".rds"), package = "LungATACViz"))
  SAEC_merged_avg <- readRDS(system.file(paste0("RDS/ATAC_raw/SAEC_merged_avg_",chr,".rds"), package = "LungATACViz"))
  # LF only has one sample, no merge
  ATII_merged_avg <- readRDS(system.file(paste0("RDS/ATAC_raw/ATII_merged_avg_",chr,".rds"), package = "LungATACViz"))



  # ATAC_deltaSVM DataTracks
  gr_deltaSVM_16HBE <- readRDS(system.file(paste0("RDS/ATAC_deltaSVM/resDeltaSVM_16HBE_DataTrack.rds"), package = "LungATACViz"))
  DeltaSVM_16HBE <- Gviz::DataTrack(gr_deltaSVM_16HBE, name = "DeltaSVM_16HBE", groups = c("positive", "negative"), type = c("h", "p"), chromosome = chr)

  gr_DeltaSVM_ATII <- readRDS(system.file(paste0("RDS/ATAC_deltaSVM/resDeltaSVM_AT2_DataTrack.rds"), package = "LungATACViz"))
  DeltaSVM_ATII <- Gviz::DataTrack(gr_DeltaSVM_ATII, name = "DeltaSVM_ATII", groups = c("positive", "negative"), type = c("h", "p"), chromosome = chr)

  gr_deltaSVM_LF <- readRDS(system.file(paste0("RDS/ATAC_deltaSVM/resDeltaSVM_LF_DataTrack.rds"), package = "LungATACViz"))
  DeltaSVM_LF <- Gviz::DataTrack(gr_deltaSVM_LF, name = "DeltaSVM_LF", groups = c("positive", "negative"), type = c("h", "p"), chromosome = chr)

  gr_deltaSVM_NHBE <- readRDS(system.file(paste0("RDS/ATAC_deltaSVM/resDeltaSVM_NHBE_DataTrack.rds"), package = "LungATACViz"))
  DeltaSVM_NHBE <- Gviz::DataTrack(gr_deltaSVM_NHBE, name = "DeltaSVM_NHBE", groups = c("positive", "negative"), type = c("h", "p"), chromosome = chr)

  gr_deltaSVM_SAEC <- readRDS(system.file(paste0("RDS/ATAC_deltaSVM/resDeltaSVM_SAEC_DataTrack.rds"), package = "LungATACViz"))
  DeltaSVM_SAEC <- Gviz::DataTrack(gr_deltaSVM_SAEC, name = "DeltaSVM_SAEC", groups = c("positive", "negative"), type = c("h", "p"), chromosome = chr)



  # GWAS tracks
  # COPD_GWAS (only those SNPs in 95% credibles sets)
  COPD_GWAS_gr <- readRDS(system.file(paste0("RDS/GWAS/COPD/95_percent_credible_sets_gviz_20200311.rds"), package = "LungATACViz"))
  COPD_GWAS <- Gviz::DataTrack(COPD_GWAS_gr, name = "COPD_GWAS: -log10(p)", groups = c("PostProb <= 0.01", "PostProb > 0.01"), type = "p", col = c("blue", "red"), chromosome = chr)

  # gene_expression_zoo: five studies from recount2: 'SRP041538', 'SRP024274', 'SRP033095', 'ERP009612', 'SRP010041': korean copd, airway basal cell, ipf, organoids, ipf2
  gr <- readRDS(system.file(paste0("RDS/gene_expression_zoo/five_studies/heatmap_data_track.rds"), package = "LungATACViz"))

  Bulk_exon_counts_from_recount2 <- Gviz::DataTrack(gr, type = c("heatmap"), showSampleNames = TRUE, cex.sampleNames = 0.6, chr = chr, name = "Bulk exon counts from recount2")

  Gviz::displayPars(Bulk_exon_counts_from_recount2) <- list(size=10)

  # gene_expression_zoo: IPF single-cell RNA-seq
  gr_IPF_sc_rnaseq <- readRDS(system.file(paste0("RDS/gene_expression_zoo/IPF_sc_rnaseq/heatmap_data_track.rds"), package = "LungATACViz"))

  IPF_scRNA_seq <- Gviz::DataTrack(gr_IPF_sc_rnaseq, type = c("heatmap"), showSampleNames = TRUE, cex.sampleNames = 0.6, chr = chr, name = "IPF scRNA-seq")

  Gviz::displayPars(IPF_scRNA_seq) <- list(size=5)

  # gene_expression_zoo: Ionocyte_single_cell_Broad_GSE102580
  gr_Ionocyte_single_cell_Broad <- readRDS(system.file(paste0("RDS/gene_expression_zoo/Ionocyte_single_cell_Broad/Ionocyte_Broad_heatmap_data_track.rds"), package = "LungATACViz"))
  Ionocyte_single_cell_Broad <- Gviz::DataTrack(gr_Ionocyte_single_cell_Broad, type = c("heatmap"), showSampleNames = TRUE, cex.sampleNames = 0.6, chr = chr, name = "Ionocyte_single_cell_Broad")

  tracks_code <- paste0("list(", paste(tracks, collapse = ", "), ")")

  ht1 <- Gviz::HighlightTrack(trackList=eval(parse(text=tracks_code)),
  start = rsLoc, width = 1,chromosome = chr,
  col = "#FF0000")

  Gviz::plotTracks(list(itrack,
                  ht1),
             chr = chr,
             from=rsLoc-(window/2), to=rsLoc+(window/2),
             transcriptAnnotation = "symbol",
            background.title = "#A4040E"
  )
  setwd(cwd)
}




