#!/usr/bin/env Rscript
# Simulated CNVs at the read-count level: heterozygous deletions (each read kept with p = 0.5) and duplications
# (+ Binomial(count, 0.5) reads) of 1, 2, 3 or 5 consecutive coding exons of one gene, planted in HG002's real
# exon counts. Noise, coverage and GC bias stay those of the real sample; only the dosage changes.
#   Rscript simulate.R HG002.counts.tsv HG002.cnv.tsv outdir [events per scenario]
# Writes outdir/<scenario>.counts.tsv (scenario = del1, dup3, ...) and outdir/truth.tsv.
args <- commandArgs(trailingOnly = TRUE)
counts <- read.delim(args[1], stringsAsFactors = FALSE)
base <- read.delim(args[2], stringsAsFactors = FALSE)      # HG002's own calls: planted events avoid them
out <- args[3]
n_events <- if (length(args) >= 4) as.integer(args[4]) else 100
dir.create(out, showWarnings = FALSE, recursive = TRUE)

gene <- sub("\\|.*", "", counts$name)
auto <- counts$chrom %in% paste0("chr", 1:22)
in_base <- rep(FALSE, nrow(counts))
for (i in seq_len(nrow(base))) {
  in_base <- in_base | (counts$chrom == base$chrom[i] & counts$end >= base$start[i] & counts$start <= base$end[i])
}
# overlapping targets (two genes sharing an exon) would blur the truth: skip them
ovl <- c(FALSE, counts$chrom[-1] == counts$chrom[-nrow(counts)] & counts$start[-1] <= counts$end[-nrow(counts)])
ovl <- ovl | c(ovl[-1], FALSE)
ok <- auto & !in_base & !ovl

truth <- list()
set.seed(20261218)
for (k in c(1, 2, 3, 5)) {
  # start rows whose k-row window lies in one gene, all rows eligible
  n <- nrow(counts)
  starts <- which(sapply(seq_len(n - k + 1), function(i) {
    idx <- i:(i + k - 1)
    all(ok[idx]) && length(unique(gene[idx])) == 1 && length(unique(counts$chrom[idx])) == 1
  }))
  for (type in c("deletion", "duplication")) {
    sim <- counts
    used <- integer()
    picked <- integer()
    genes_used <- character()
    for (s in sample(starts)) {
      if (length(picked) == n_events) break
      if (gene[s] %in% genes_used) next
      if (length(used) && min(abs(used - s)) < 50) next          # events >= 50 targets apart
      picked <- c(picked, s); used <- c(used, s); genes_used <- c(genes_used, gene[s])
    }
    for (s in picked) {
      idx <- s:(s + k - 1)
      if (type == "deletion") sim$count[idx] <- rbinom(k, counts$count[idx], 0.5)
      else sim$count[idx] <- counts$count[idx] + rbinom(k, counts$count[idx], 0.5)
    }
    scen <- paste0(if (type == "deletion") "del" else "dup", k)
    write.table(sim, file.path(out, paste0(scen, ".counts.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    truth[[scen]] <- data.frame(scenario = scen, type = type, nexons = k, chrom = counts$chrom[picked],
                                start = counts$start[picked], end = counts$end[picked + k - 1], gene = gene[picked],
                                expected_reads = sapply(picked, function(s) sum(counts$count[s:(s + k - 1)])))
    cat(scen, length(picked), "events\n")
  }
}
write.table(do.call(rbind, truth), file.path(out, "truth.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
