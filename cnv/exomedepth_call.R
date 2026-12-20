#!/usr/bin/env Rscript
# Exon-level CNV calls with ExomeDepth for one sample against a reference panel of same-kit exomes.
#   Rscript cnv/exomedepth_call.R --test S.counts.tsv --sex Male --panel panel_dir --out S.cnv.tsv --qc S.cnv_qc.tsv
# panel_dir/panel.tsv lists the references: sample <TAB> sex <TAB> counts file (relative to panel_dir).
# Autosomes are called against the best-matching references (select.reference.set); chrX only against references of
# the same sex (needs >= 2), because male and female X depth differ twofold. Samples named like the test sample are
# left out of the panel (leave-one-out validation).
suppressPackageStartupMessages({
  library(optparse)
  library(ExomeDepth)
})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--test"), make_option("--sample", default = ""), make_option("--sex", default = ""),
  make_option("--panel"), make_option("--out"), make_option("--qc"),
  make_option("--transition", type = "double", default = 1e-4))))
stopifnot(!is.null(opt$test), !is.null(opt$panel), !is.null(opt$out), !is.null(opt$qc))

test <- read.delim(opt$test, stringsAsFactors = FALSE)
man <- read.delim(file.path(opt$panel, "panel.tsv"), stringsAsFactors = FALSE)   # sample, sex, counts
if (nzchar(opt$sample)) man <- man[man$sample != opt$sample, ]
ref <- lapply(man$counts, function(f) read.delim(file.path(opt$panel, f), stringsAsFactors = FALSE))
for (r in ref) stopifnot(identical(r$name, test$name))
ref.mat <- sapply(ref, function(r) r$count)
colnames(ref.mat) <- man$sample

empty <- data.frame(chrom = character(), start = integer(), end = integer(), type = character(),
                    nexons = integer(), BF = numeric(), reads_expected = numeric(), reads_observed = numeric(),
                    reads_ratio = numeric(), exons = character(), references = character())

call_region <- function(idx, cols, label) {
  if (length(cols) < 1 || sum(idx) == 0) return(list(calls = empty, qc = NULL))
  bin <- (test$end[idx] - test$start[idx] + 1) / 1000
  choice <- suppressWarnings(select.reference.set(test.counts = test$count[idx],
                                                  reference.counts = ref.mat[idx, cols, drop = FALSE],
                                                  bin.length = bin, n.bins.reduced = 10000))
  chosen <- choice$reference.choice
  reference <- rowSums(ref.mat[idx, chosen, drop = FALSE])
  ed <- suppressWarnings(new("ExomeDepth", test = test$count[idx], reference = reference,
                             formula = "cbind(test, reference) ~ 1"))
  ed <- suppressWarnings(CallCNVs(ed, transition.probability = opt$transition,
                                  chromosome = test$chrom[idx], start = test$start[idx], end = test$end[idx],
                                  name = test$name[idx]))
  qc <- data.frame(region = label, references = paste(chosen, collapse = ","), n_references = length(chosen),
                   correlation = cor(test$count[idx], reference), test_reads = sum(test$count[idx]),
                   reference_reads = sum(reference))
  cv <- ed@CNV.calls
  # CallCNVs occasionally reports a segment whose Bayes factor is negative (the data favour normal copy number); these
  # come with a read ratio that contradicts the call type (e.g. a "deletion" at ratio 1.2) and are dropped
  if (!is.null(cv) && nrow(cv) > 0) cv <- cv[cv$BF > 0, ]
  if (is.null(cv) || nrow(cv) == 0) return(list(calls = empty, qc = qc))
  # ExomeDepth may reorder exons internally, so start.p/end.p are not indices into our table: map by coordinates
  sub <- test[idx, ]
  exons <- mapply(function(ch, s, e) {
    hit <- sub$name[sub$chrom == ch & sub$start >= s & sub$end <= e]
    paste(hit, collapse = ";")
  }, as.character(cv$chromosome), cv$start, cv$end)
  calls <- data.frame(chrom = cv$chromosome, start = cv$start, end = cv$end, type = cv$type,
                      nexons = cv$nexons, BF = round(cv$BF, 2), reads_expected = cv$reads.expected,
                      reads_observed = cv$reads.observed, reads_ratio = round(cv$reads.ratio, 3),
                      exons = unname(exons),
                      references = paste(chosen, collapse = ","))
  list(calls = calls, qc = qc)
}

autosomes <- test$chrom %in% paste0("chr", 1:22)
res <- list(call_region(autosomes, colnames(ref.mat), "autosomes"))
sex <- tolower(opt$sex)
same_sex <- man$sample[tolower(man$sex) == sex]
if (sex %in% c("male", "female") && length(same_sex) >= 2) {
  res[[2]] <- call_region(test$chrom == "chrX", same_sex, "chrX")
} else {
  message("chrX not called: sex unknown or fewer than 2 same-sex references")
}
calls <- do.call(rbind, lapply(res, `[[`, "calls"))
qc <- do.call(rbind, lapply(res, `[[`, "qc"))
write.table(calls, opt$out, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(qc, opt$qc, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("%d CNV calls (%d deletions, %d duplications); %s\n", nrow(calls), sum(calls$type == "deletion"),
            sum(calls$type == "duplication"),
            paste(sprintf("%s r=%.4f refs=%s", qc$region, qc$correlation, qc$references), collapse = "; ")))
