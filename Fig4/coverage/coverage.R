# Description: Generates Circos plots from BLASTN hits (outfmt 6, 12 columns).
# Usage: Rscript circos_from_blastn.R <blastn_hits.txt> <output_prefix>
# Example BLASTN command:
#   blastn -task megablast -query otu_concoct.fa -db REF_db \
#          -outfmt 6 -evalue 1e-5 -num_threads 4 -out blastn_hits

## ------------- Step 1: Setup -------------
args <- commandArgs(trailingOnly = TRUE)
hits_file <- ifelse(length(args) >= 1, args[1], "blastn_hits")
out_prefix <- ifelse(length(args) >= 2, args[2], "circos_aichi_pairwise")

suppressPackageStartupMessages({
  library(circlize)
  library(svglite)
})

## ---------- Step 2: Blocks----------
# qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore
hits <- read.delim(hits_file, header = FALSE, stringsAsFactors = FALSE)
stopifnot(ncol(hits) == 14)
names(hits) <- c("qseqid","sseqid","pident","length","mismatch","gapopen",
                 "qstart","qend","sstart","send","evalue","bitscore", "qlen","slen")


# Thresholds: identity >= 85%, alignment length >= 100 bp
hits <- hits[hits$pident >= 85 & hits$length >= 100, ]
# Coordinate normalization (for reverse strand hits where sstart > send, 
# convert to start<=end first before calculating overlaps)
hits$q1 <- pmin(hits$qstart, hits$qend); hits$q2 <- pmax(hits$qstart, hits$qend)
hits$s1 <- pmin(hits$sstart, hits$send); hits$s2 <- pmax(hits$sstart, hits$send)

# Greedy filtering: sort by length descending; if a new block overlaps > 80% 
# with an already kept block on any genome, discard it
hits <- hits[order(-hits$length), ]
keep <- c()
for (i in seq_len(nrow(hits))) {
  ok <- TRUE
  for (k in keep) {
    ov_q <- max(0, min(hits$q2[i], hits$q2[k]) - max(hits$q1[i], hits$q1[k]))
    ov_s <- max(0, min(hits$s2[i], hits$s2[k]) - max(hits$s1[i], hits$s1[k]))
    if (ov_q / hits$length[i] > 0.8 || ov_s / hits$length[i] > 0.8) { ok <- FALSE; break }
  }
  if (ok) keep <- c(keep, i)
}
hits <- hits[keep, ]

## ---------- Step3：circlize plot ----------

SECTORS <- sapply(unique(c(hits$qseqid, hits$sseqid)), function(id)
  max(c(hits$qlen[hits$qseqid == id], hits$slen[hits$sseqid == id]), na.rm = TRUE))

pal <- colorRamp2(c(85, 90, 95, 100),
                  c("#440154", "#31688E", "#35B779", "#FDE725"))

draw_plot <- function() {
  circos.clear()
  par(mar = c(1, 1, 3, 1))
  circos.par(gap.degree = 8, start.degree = 90,
             track.margin = c(0.002, 0.002),
             cell.padding = c(0.002, 0.01, 0.002, 0.01))
  circos.initialize(factors = factor(names(SECTORS), levels = names(SECTORS)),
                    xlim = cbind(0, as.numeric(SECTORS)))
  circos.track(ylim = c(0, 1), track.height = 0.1,
               bg.col = c("#BFD7EA", "#F4C7C3"), bg.border = "grey30",
               panel.fun = function(x, y) {
                 sn <- get.cell.meta.data("sector.index")
                 circos.axis(h = "bottom",
                             major.at = seq(0, SECTORS[sn], by = 2000),
                             labels = paste0(seq(0, SECTORS[sn], by = 2000)/1000, "kb"),
                             labels.cex = 0.55, minor.ticks = 4)
               })
  for (i in seq_len(nrow(hits))) {
    col <- pal(hits$pident[i])
    circos.link(hits$qseqid[i], c(hits$qstart[i], hits$qend[i]),
                hits$sseqid[i], c(hits$sstart[i], hits$send[i]),
                col = adjustcolor(col, alpha.f = 0.65),
                border = col, lwd = 0.8)
  }
}

svglite(paste0(out_prefix, ".svg"), width = 5, height = 5,
        bg = "transparent"); draw_plot(); dev.off()
png(paste0(out_prefix, ".png"), width = 3, height = 3, units = "in",
    res = 200, bg = "transparent")
draw_plot(); dev.off()
