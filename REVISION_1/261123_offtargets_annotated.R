#!/usr/bin/env Rscript
# Off-target search for sh22 / sh190 / MOE10 / LNA4 in the mouse genome (mm39),
# pure R - no bowtie, samtools or bedtools, so it runs on Windows.
#
# One-time setup (~1 GB download, mostly the genome package):
#   install.packages("BiocManager")
#   BiocManager::install(c("BSgenome.Mmusculus.UCSC.mm39",
#                          "TxDb.Mmusculus.UCSC.mm39.refGene",
#                          "org.Mm.eg.db", "Biostrings", "GenomicFeatures"))
#
# Runtime: roughly 20-45 min on a laptop. It searches each oligo and its
# reverse complement across all 21 chromosomes, allowing up to 1 mismatch,
# and records the exact mismatch count for every hit.
install.packages("BiocManager")
BiocManager::install(c("BSgenome.Mmusculus.UCSC.mm39",
                       "TxDb.Mmusculus.UCSC.mm39.refGene",
                       "org.Mm.eg.db",
                       "Biostrings",
                       "GenomicFeatures"))
getwd ()
setwd ("../Desktop/IGBMC/ASO_ShRNA/STIM1therORAI1_LPG_SPS26/REVISION_1/")

suppressPackageStartupMessages({
  library(BSgenome.Mmusculus.UCSC.mm39)
  library(TxDb.Mmusculus.UCSC.mm39.refGene)
  library(org.Mm.eg.db)
  library(GenomicFeatures)
  library(dplyr)
})

genome <- BSgenome.Mmusculus.UCSC.mm39
txdb   <- TxDb.Mmusculus.UCSC.mm39.refGene
chrs   <- paste0("chr", c(1:19, "X", "Y"))

oligos <- DNAStringSet(c(
  sh22                      = "TCCGGATTGCTGTGACTCGGG",
  sh22_core16_CCGGtrimmed   = "ATTGCTGTGACTCGGG",
  sh190                     = "TGCTCGTTGAGGCTCATC",
  MOE10                     = "GGCTCATCACCTCGGAGTAA",
  LNA4                      = "GTGGGTGCCCGGTGTT"
))

MAX_MM <- 1L   # set to 2 if the mouse on-target itself carries a mismatch

# ---------------------------------------------------------------- 1. search
res <- list()
for (chr in chrs) {
  sq <- genome[[chr]]
  message("scanning ", chr, " (", round(length(sq)/1e6), " Mb)")
  for (nm in names(oligos)) {
    for (sd in c("+", "-")) {
      pat <- if (sd == "+") oligos[[nm]] else reverseComplement(oligos[[nm]])
      m <- matchPattern(pat, sq, max.mismatch = MAX_MM, with.indels = FALSE)
      if (!length(m)) next
      nmm <- neditStartingAt(pat, sq, starting.at = start(m), with.indels = FALSE)
      res[[length(res) + 1L]] <- data.frame(
        oligo      = nm,
        chr        = chr,
        start      = start(m),
        end        = end(m),
        hit_strand = sd,
        n_mm       = as.integer(nmm),
        matched    = as.character(m),
        stringsAsFactors = FALSE
      )
    }
  }
}
hits_df <- bind_rows(res)
if (!nrow(hits_df)) stop("no hits at all - check the oligo sequences")

# ---------------------------------------------------------------- 2. annotate
gr <- GRanges(hits_df$chr, IRanges(hits_df$start, hits_df$end),
              strand = hits_df$hit_strand)
mcols(gr) <- hits_df[, c("oligo", "n_mm", "matched")]

gn <- genes(txdb, single.strand.genes.only = TRUE)
gn$symbol <- mapIds(org.Mm.eg.db, keys = gn$gene_id,
                    column = "SYMBOL", keytype = "ENTREZID",
                    multiVals = "first")
ex <- reduce(exons(txdb))

# ignore.strand: we want the gene a hit sits in regardless of orientation,
# then compare orientations ourselves (that is the biologically useful part)
ov <- findOverlaps(gr, gn, ignore.strand = TRUE)
exo <- overlapsAny(gr, ex, ignore.strand = TRUE)

out <- as.data.frame(gr)[queryHits(ov), ] |>
  mutate(gene        = gn$symbol[subjectHits(ov)],
         gene_strand = as.character(strand(gn))[subjectHits(ov)],
         exonic      = exo[queryHits(ov)])

# hits in no gene at all are dropped by the join above - add them back
no_gene <- setdiff(seq_along(gr), queryHits(ov))
if (length(no_gene)) {
  out <- bind_rows(out, as.data.frame(gr)[no_gene, ] |>
                     mutate(gene = NA_character_, gene_strand = NA_character_,
                            exonic = exo[no_gene]))
}

out <- out |>
  mutate(
    locus  = sprintf("%s:%d-%d(%s)", seqnames, start, end, strand),
    region = case_when(is.na(gene) ~ "intergenic",
                       exonic      ~ "exonic",
                       TRUE        ~ "intronic"),
    # antisense to the transcript = RNase H (ASO) or RISC (shRNA) competent
    vs_transcript = case_when(
      is.na(gene_strand)                      ~ NA_character_,
      as.character(strand) != gene_strand     ~ "antisense",
      TRUE                                    ~ "sense")
  ) |>
  dplyr::select(oligo, n_mm, locus, chr = seqnames, start, end,
         hit_strand = strand, gene, region, vs_transcript, matched) |>
  arrange(oligo, n_mm, desc(region == "exonic"), chr, start)

write.csv(out, "offtargets_annotated.csv", row.names = FALSE)

# ---------------------------------------------------------------- 3. summary
cat("\n== hits per oligo and mismatch count ==\n")
print(table(out$oligo, out$n_mm))

cat("\n== positive control: Orai1 ==\n")
ctrl <- subset(out, !is.na(gene) & gene == "Orai1")
if (nrow(ctrl)) print(ctrl, row.names = FALSE) else
  cat("  NOT FOUND - check oligo orientation / sh22 trimming before trusting the rest\n")

cat("\n== perfect matches outside Orai1 (these are the real off-targets) ==\n")
print(subset(out, n_mm == 0 & (is.na(gene) | gene != "Orai1")), row.names = FALSE)

cat("\n== 1 mismatch, inside a transcript, antisense orientation ==\n")
print(subset(out, n_mm == 1 & !is.na(gene) & gene != "Orai1" &
               vs_transcript == "antisense"), row.names = FALSE)

cat("\nfull table -> offtargets_annotated.csv\n")

