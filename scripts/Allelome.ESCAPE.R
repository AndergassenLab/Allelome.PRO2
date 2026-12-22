#!/usr/bin/env Rscript
##*****************************************************##
## Allelome.ESCAPE: call XCI escape from replicates     ##
##*****************************************************##
## Takes the locus_table.txt of several Allelome.PRO2 runs and asks, for every
## chrX gene in every group of replicates, whether the inactive X contributes
## more than a set fraction of the reads (default 10%).
##
##   reads    xi_reads[g,r] ~ BetaBinomial(total_reads[g,r], mu[g], rho)
##   prior    mu[g]         ~ Beta(a, b)
##
## mu[g]  inactive-X fraction of gene g
## rho    extra variation between replicates (0 = plain binomial). One value per
##        group, estimated from all genes together: 3 replicates cannot give a
##        usable estimate gene by gene.
## a, b   estimated from all chrX genes of the group (empirical Bayes), or fixed
##        with --prior.
##
## Two answers per gene:
##   bb_pval           beta-binomial likelihood ratio test, H0 mu <= threshold
##   post_prob_escape  P(mu > threshold | reads), which gives the call:
##                     escape    >= cutoff      (default 0.95)
##                     silenced  <= 1 - cutoff
##                     uncertain in between

suppressMessages(library(optparse))

opt <- parse_args(OptionParser(
  usage = "Rscript Allelome.ESCAPE.R -i samples.tsv -o output_directory/ [options]",
  option_list = list(
    make_option(c("-i","--input"),     type="character", help="Tab-separated sample sheet with the columns: sample, group, file (path to locus_table.txt)"),
    make_option(c("-o","--output"),    type="character", help="Output directory"),
    make_option(c("-n","--name"),      type="character", default="escape", help="Prefix of the output files [default %default]"),
    make_option(c("-x","--threshold"), type="double",    default=0.1,  help="Inactive-X fraction above which a gene escapes [default %default]"),
    make_option(c("-e","--xi_allele"), type="character", default="A2", help="Allele on the inactive X, A1 or A2 [default %default]"),
    make_option(c("-t","--total_reads"), type="integer", default=20,   help="Min. reads per gene and sample [default %default]"),
    make_option(c("-m","--min_samples"), type="integer", default=2,    help="Min. samples per gene that pass -t [default %default]"),
    make_option(c("-c","--cutoff"),    type="double",    default=0.95, help="Posterior probability needed for a call [default %default]"),
    make_option(c("-p","--prior"),     type="character", default="auto", help="Beta prior as a,b (e.g. 1,1 for flat), or auto to estimate it [default %default]"),
    make_option(c("-d","--rho"),       type="character", default="auto", help="Overdispersion between replicates, or auto to estimate it [default %default]"),
    make_option(c("-s","--chr"),       type="character", default="chrX", help="Chromosome to test [default %default]")
  )))

if (is.null(opt$input) || is.null(opt$output)) stop("Both -i and -o are required. See --help.")
if (!file.exists(opt$input))   stop("Sample sheet not found: ", opt$input)
if (!dir.exists(opt$output))   stop("Output directory not found: ", opt$output)
if (!opt$xi_allele %in% c("A1","A2"))         stop("-e must be A1 or A2")
if (opt$threshold <= 0 || opt$threshold >= 1) stop("-x must be between 0 and 1")
if (opt$cutoff <= 0.5 || opt$cutoff >= 1)     stop("-c must be between 0.5 and 1")

prior_fixed <- NULL
if (opt$prior != "auto") {
  prior_fixed <- suppressWarnings(as.numeric(strsplit(opt$prior, ",")[[1]]))
  if (length(prior_fixed) != 2 || anyNA(prior_fixed) || any(prior_fixed <= 0)) stop("--prior must be auto or two positive numbers, e.g. 1,1")
}
rho_fixed <- NULL
if (opt$rho != "auto") {
  rho_fixed <- suppressWarnings(as.numeric(opt$rho))
  if (is.na(rho_fixed) || rho_fixed <= 0 || rho_fixed >= 1) stop("--rho must be auto or between 0 and 1")
}


######------ Read locus tables ------######
sheet <- read.delim(opt$input, stringsAsFactors=FALSE)
if (!all(c("sample","group","file") %in% colnames(sheet))) stop("The sample sheet needs the columns sample, group and file")
if (anyDuplicated(sheet$sample)) stop("Sample names in the sample sheet must be unique")
if (any(!file.exists(sheet$file))) stop("Not found: ", paste(sheet$file[!file.exists(sheet$file)], collapse=", "))

reads <- do.call(rbind, lapply(seq_len(nrow(sheet)), function(i) {
  x <- read.delim(sheet$file[i], stringsAsFactors=FALSE)
  x <- x[x$chr == opt$chr & x$total_reads >= opt$total_reads, ]
  if (!nrow(x)) { warning("No ", opt$chr, " genes with enough reads in ", sheet$file[i]); return(NULL) }
  data.frame(sample=sheet$sample[i], group=sheet$group[i], x[,c("chr","start","end","name")],
             y=x[[paste0(opt$xi_allele,"_reads")]], n=x$total_reads)
}))
if (is.null(reads)) stop("No ", opt$chr, " genes left to test")
reads$gene <- paste(reads$chr, reads$start, reads$end, reads$name, sep="|")
if (anyDuplicated(reads[,c("sample","gene")])) stop("A gene is listed twice for the same sample")


######------ Model ------######
# mu (the true inactive-X share) is split into narrow bins, like a histogram, because the
# beta-binomial has no closed-form posterior. The threshold is one of the bin boundaries,
# so each bin is fully above or below it.
edges <- sort(unique(round(c(0, 10^seq(-6,-2,length.out=60), seq(0.01,0.3,by=0.001), seq(0.3,1,by=0.005), opt$threshold), 10)))
mid   <- (head(edges,-1) + tail(edges,-1)) / 2
above <- mid > opt$threshold

# log beta-binomial likelihood, without the binomial coefficient (it does not depend on the parameters)
bb_loglik <- function(y, n, mu, rho) {
  s <- (1 - rho) / rho
  lbeta(y + mu*s, n - y + (1-mu)*s) - lbeta(mu*s, (1-mu)*s)
}
# genes x bins matrix: replicates of a gene are summed
gene_loglik <- function(d, rho) {
  ll <- vapply(mid, function(m) bb_loglik(d$y, d$n, m, rho), numeric(nrow(d)))
  rowsum(matrix(ll, nrow=nrow(d)), d$gene, reorder=FALSE)
}
prior_mass <- function(a, b) diff(pbeta(edges, a, b))
fit_prior <- function(ll, fixed=NULL) {
  top <- apply(ll, 1, max)
  lik <- exp(ll - top)
  marginal <- function(a, b) sum(top) + sum(log(pmax(as.vector(lik %*% prior_mass(a, b)), 1e-300)))
  if (!is.null(fixed)) return(list(a=fixed[1], b=fixed[2], value=marginal(fixed[1], fixed[2])))
  # bounded: a from 0.02, b up to 5000
  o <- optim(log(c(0.5, 10)), function(p) -marginal(exp(p[1]), exp(p[2])), method="L-BFGS-B",
             lower=log(c(0.02, 0.1)), upper=log(c(50, 5000)))
  list(a=exp(o$par[1]), b=exp(o$par[2]), value=-o$value)
}
fit_group <- function(d) {
  if (is.null(rho_fixed)) {
    # rho is always estimated with the best-fitting prior, also when --prior is set: a prior that does
    # not fit the genes would otherwise be compensated by a far too large rho, and nearly every gene
    # would become uncertain
    lr <- optimize(function(lr) fit_prior(gene_loglik(d, exp(lr)))$value, log(c(1e-5, 0.5)), maximum=TRUE, tol=0.02)$maximum
    rho <- exp(lr)
  } else rho <- rho_fixed
  ll <- gene_loglik(d, rho)
  c(fit_prior(ll, prior_fixed)[c("a","b")], list(rho=rho, ll=ll))
}
# one-sided likelihood ratio test, H0 mu <= threshold
bb_test <- function(y, n, rho) {
  if (sum(y)/sum(n) <= opt$threshold && mean(y/n) <= opt$threshold) return(1)
  f <- function(m) sum(bb_loglik(y, n, m, rho))
  best <- optimize(f, c(1e-6, 1-1e-6), maximum=TRUE, tol=1e-6)
  if (best$maximum <= opt$threshold) return(1)
  0.5 * pchisq(2*max(best$objective - f(opt$threshold), 0), 1, lower.tail=FALSE)
}


######------ Run per group ------######
results <- list(); params <- list()
for (g in unique(reads$group)) {
  d <- reads[reads$group == g, ]
  d <- d[ave(d$n, d$gene, FUN=length) >= opt$min_samples, ]
  if (!nrow(d)) { warning("Group ", g, ": no gene covered in ", opt$min_samples, " samples, skipped"); next }
  n_genes <- length(unique(d$gene))
  if (n_genes < 50 && (is.null(prior_fixed) || is.null(rho_fixed)))
    warning("Group ", g, ": only ", n_genes, " genes to estimate the prior and rho from. Consider --prior and --rho.")

  fit  <- fit_group(d)
  post <- exp(fit$ll - apply(fit$ll, 1, max)) %*% diag(prior_mass(fit$a, fit$b))
  post <- post / rowSums(post)
  cum  <- t(apply(post, 1, cumsum))
  prob <- rowSums(post[, above, drop=FALSE])
  by_gene <- split(d, factor(d$gene, levels=rownames(fit$ll)))
  first <- d[match(rownames(fit$ll), d$gene), ]

  res <- data.frame(
    group=g, chr=first$chr, start=first$start, end=first$end, name=first$name,
    n_samples   = vapply(by_gene, nrow, 1L),
    xi_reads    = vapply(by_gene, function(x) sum(x$y), 1),
    total_reads = vapply(by_gene, function(x) sum(x$n), 1),
    median_xi_ratio = round(vapply(by_gene, function(x) median(x$y/x$n), 1), 4),
    bb_pval = vapply(by_gene, function(x) bb_test(x$y, x$n, fit$rho), 1),
    stringsAsFactors=FALSE)
  res$bb_padj   <- p.adjust(res$bb_pval, method="BH")
  res$post_mean <- round(as.vector(post %*% mid), 4)
  res$ci_low    <- round(edges[-1][apply(cum, 1, function(x) which(x >= 0.025)[1])], 4)
  res$ci_high   <- round(edges[-1][apply(cum, 1, function(x) which(x >= 0.975 - 1e-12)[1])], 4)
  res$post_prob_escape <- signif(prob, 4)
  res$call <- ifelse(prob >= opt$cutoff, "escape", ifelse(prob <= 1 - opt$cutoff, "silenced", "uncertain"))
  results[[g]] <- res[order(-prob, -res$post_mean), ]
  params[[g]]  <- data.frame(group=g, n_genes=n_genes, n_samples=length(unique(d$sample)), prior_a=signif(fit$a,4), prior_b=signif(fit$b,4),
                             prior_mean=signif(fit$a/(fit$a+fit$b),4), rho=signif(fit$rho,4),
                             escape=sum(res$call=="escape"), uncertain=sum(res$call=="uncertain"), silenced=sum(res$call=="silenced"))
  message(sprintf("%s: %d genes, rho = %.4f, prior Beta(%.3f, %.2f): %d escape, %d uncertain, %d silenced", g, n_genes, fit$rho, fit$a, fit$b,
                  params[[g]]$escape, params[[g]]$uncertain, params[[g]]$silenced))
}
if (!length(results)) stop("No group could be tested")


######------ Write output ------######
out <- file.path(opt$output, opt$name)
write.table(do.call(rbind, results), paste0(out, "_calls.txt"),      sep="\t", quote=FALSE, row.names=FALSE)
write.table(do.call(rbind, params),  paste0(out, "_parameters.txt"), sep="\t", quote=FALSE, row.names=FALSE)
