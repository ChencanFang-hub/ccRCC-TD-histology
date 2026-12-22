# Run from the repository root. Input rows are gene symbols, columns are samples.
read_panel <- function(name) {
  x <- read.delim(file.path("resources", name))
  split(x$gene, x$program)
}
standardize <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x)))
  (x - mean(x, na.rm = TRUE)) / s
}
rna <- function(x, reference = c("cohort", "tcga")) {
  reference <- match.arg(reference)
  stopifnot(!anyDuplicated(rownames(x)), all(is.finite(x)))
  if (reference == "tcga") {
    genes <- readLines("resources/tcga_genes.txt")
    if (!all(genes %in% rownames(x))) stop("TCGA reference requires the full ranking universe")
    x <- x[genes, , drop = FALSE]
  }
  sets <- read_panel("genes.tsv")[c("T", "D")]
  coverage <- vapply(sets, function(g) sum(g %in% rownames(x)), integer(1))
  if (!all(coverage > 0)) stop("No overlap with at least one program")
  message("Measured T and D genes: ", paste(coverage, collapse = ", "))
  # The common positive ssGSEA range divisor cancels under z-standardization.
  par <- GSVA::ssgseaParam(x, sets, alpha = 0.25, normalize = FALSE)
  y <- GSVA::gsva(par, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  if (reference == "tcga") {
    r <- read.delim("resources/rna_reference.tsv", row.names = 1)[rownames(y), ]
    z <- (y - r$mean) / r$sd
  } else {
    z <- t(scale(t(y)))
  }
  if (!all(is.finite(z))) stop("Undefined z scores. Check cohort size and variation")
  data.frame(sample = colnames(x), T = z["T", ], D = z["D", ], TD = z["D", ] - z["T", ])
}
protein <- function(x, platform = c("tmt", "dia", "fuscc", "tj")) {
  platform <- match.arg(platform)
  sets <- read_panel("proteins.tsv")
  x <- x[rownames(x) %in% unlist(sets), , drop = FALSE]
  if (platform %in% c("fuscc", "dia")) {
    x[x <= 0] <- NA_real_
    x <- log2(x)
  }
  if (platform == "tj") x[x == 0] <- NA_real_
  if (anyDuplicated(rownames(x))) {
    if (platform != "fuscc") stop("Duplicate symbols outside FUSCC")
    x <- rowsum(replace(x, is.na(x), 0), rownames(x)) / rowsum(1L * !is.na(x), rownames(x))
  }
  if (!nrow(x) || ncol(x) < 2 || any(is.infinite(x))) stop("Check protein coverage and cohort")
  z <- t(apply(x, 1, standardize))
  side <- function(k) z[rownames(z) %in% sets[[k]], , drop = FALSE]
  n <- function(k) colSums(is.finite(side(k)))
  td <- colMeans(side("D"), na.rm = TRUE) - colMeans(side("T"), na.rm = TRUE)
  td[n("T") == 0 | n("D") == 0] <- NA_real_
  data.frame(sample = colnames(x), n_T = n("T"), n_D = n("D"), protein_TD = td)
}
if (sys.nframe() == 0L) {
  a <- commandArgs(TRUE)
  stopifnot(length(a) == 4, a[1] %in% c("rna", "protein"), !file.exists(a[4]))
  tab <- read.delim(a[3], check.names = FALSE, comment.char = "", quote = "", na.strings = c("", "NA"))
  x <- as.matrix(tab[-1])
  rownames(x) <- tab[[1]]
  stopifnot(is.numeric(x), !anyDuplicated(colnames(x)))
  ans <- if (a[1] == "rna") rna(x, a[2]) else protein(x, a[2])
  write.table(ans, a[4], sep = "\t", quote = FALSE, row.names = FALSE)
}
