#!/usr/bin/env Rscript
# Read counts per coding exon for one BAM (ExomeDepth::getBamCounts: read pairs with MAPQ >= 20, counted at the
# fragment midpoint).
#   Rscript cnv/exomedepth_counts.R --bam S.bam --targets mane_cds_exons.bed --out S.counts.tsv
# Output TSV: chrom, start (1-based), end, name, count. The targets file is the BED from cnv/make_targets.py.
suppressPackageStartupMessages({
  library(optparse)
  library(ExomeDepth)
})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--bam"), make_option("--targets"), make_option("--out"))))
stopifnot(!is.null(opt$bam), !is.null(opt$targets), !is.null(opt$out))

bed <- read.delim(opt$targets, header = FALSE, stringsAsFactors = FALSE,
                  col.names = c("chromosome", "start", "end", "name"))
# getBamCounts takes BED (0-based) starts and returns 1-based ones; it keeps the name column as `exon`.
bai <- sub("\\.bam$", ".bai", opt$bam)
if (!file.exists(bai)) bai <- paste0(opt$bam, ".bai")
counts <- suppressWarnings(suppressMessages(
  getBamCounts(bed.frame = bed, bam.files = opt$bam, index.files = bai, include.chr = FALSE)))
counts <- as.data.frame(counts)
# rows come back grouped in getBamCounts' own chromosome order: restore the targets' order by (unique) name
stopifnot(!anyDuplicated(bed$name), nrow(counts) == nrow(bed))
counts <- counts[match(bed$name, counts$exon), ]
stopifnot(!anyNA(counts$exon), identical(counts$exon, bed$name), all(counts$start == bed$start + 1L),
          all(counts$chromosome == bed$chromosome))
out <- data.frame(chrom = counts$chromosome, start = counts$start, end = counts$end,
                  name = counts$exon, count = as.integer(round(counts[[ncol(counts)]])))
write.table(out, opt$out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%s: %d targets, %.0f reads in targets, median %.0f per target\n",
            basename(opt$bam), nrow(out), sum(out$count), median(out$count)))
