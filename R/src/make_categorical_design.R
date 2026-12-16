## ------------------------------------------------------------------
## make_categorical_design()
##
## Categorical analogue of make_cutoff_design(): for each categorical
## variable k it builds the 0/1 "cutoff" columns X_ikq = I(X_ik in S_kq),
## where S_kq is a subset of the modalities. Same output structure as
## make_cutoff_design(): a named list, element k = n x Q_k matrix, so the
## two can be combined with c() and passed to the Gibbs samplers.
##
## type (one value, or one per variable):
##   "onehot"    : S = {level}            one level vs all the others
##                 (reference level dropped by default, see below)
##                 Q_k = L - 1             (L if drop_reference = FALSE)
##   "ordinal"   : S = {levels above l_j} cumulative split, exact analogue
##                 of the quantile cutoffs: I(X_k > l_j), j = 1..L-1
##                 Q_k = L - 1             (uses the order of the levels)
##   "partition" : every split of the modalities into two groups
##                 Q_k = 2^(L-1) - 1       (each split counted once)
##                 NOTE: the columns are linearly dependent (e.g. {A} + {B}
##                 = {A,B}): 2^(L-1)-1 columns, only L-1 degrees of freedom.
##                 The posterior is proper (proper priors) and the sparse
##                 prior favours ONE split, but betas of dependent splits are
##                 not separately identified if included together; read the
##                 result through PIP_any_k and the top-PIP split. For L = 3
##                 it equals "onehot" with drop_reference = FALSE.
##
## levels         : optional list (one element per variable) with the
##                  modalities in the order to use (needed for "ordinal" if
##                  the variable is not already an ordered factor).
## drop_reference : "onehot" only. TRUE (default) drops the first level:
##                  with all L indicators their sum is 1, i.e. collinear
##                  with the intercept alpha of tau(X).
## min_n          : drop splits with fewer than min_n units on either side.
## max_levels_partition : safety cap for "partition" (2^(L-1)-1 columns).
## ------------------------------------------------------------------
make_categorical_design <- function(X, type = "onehot", levels = NULL,
                                    drop_reference = TRUE, min_n = 1,
                                    max_levels_partition = 8) {

  if (is.atomic(X) && is.null(dim(X))) X <- data.frame(X1 = X)
  X <- as.data.frame(X, stringsAsFactors = FALSE)
  p <- ncol(X)
  var_names <- if (!is.null(colnames(X))) colnames(X) else paste0("X", 1:p)

  type <- rep_len(type, p)
  stopifnot(all(type %in% c("onehot", "ordinal", "partition")))
  if (!is.null(levels)) stopifnot(is.list(levels), length(levels) == p)

  out <- lapply(1:p, function(k) {
    x <- X[[k]]
    if (anyNA(x)) stop(var_names[k], ": missing values are not allowed")
    lev <- if (!is.null(levels) && !is.null(levels[[k]])) as.character(levels[[k]])
           else if (is.factor(x)) base::levels(droplevels(x))
           else as.character(sort(unique(x)))
    f <- factor(as.character(x), levels = lev)
    if (anyNA(f)) stop(var_names[k], ": values not listed in 'levels'")
    L <- length(lev)
    if (L < 2) stop(var_names[k], ": needs at least 2 modalities")

    # ---- the subsets S_kq of modalities (one per column) ----
    sets <- switch(type[k],
      onehot = {
        s <- as.list(lev)
        if (drop_reference) s[-1] else s
      },
      ordinal = lapply(1:(L - 1), function(j) lev[(j + 1):L]),
      partition = {
        if (L > max_levels_partition)
          stop(var_names[k], ": ", L, " levels give ", 2^(L - 1) - 1,
               " partitions; raise max_levels_partition or use 'onehot'")
        others <- lev[-1]          # S never contains lev[1]: each split once
        unlist(lapply(seq_along(others), function(m)
          combn(others, m, simplify = FALSE)), recursive = FALSE)
      })

    labels <- switch(type[k],
      onehot    = paste0("=", unlist(sets)),
      ordinal   = paste0(">", lev[1:(L - 1)]),
      partition = sapply(sets, function(S) paste0("{", paste(S, collapse = ","), "}")))

    M <- sapply(sets, function(S) as.numeric(f %in% S))
    M <- matrix(M, nrow = length(f))
    colnames(M) <- labels

    # ---- drop splits with too few units on one side ----
    n1   <- colSums(M)
    keep <- n1 >= min_n & (length(f) - n1) >= min_n
    if (!any(keep)) stop(var_names[k], ": no split has min_n units on both sides")
    M    <- M[, keep, drop = FALSE]
    sets <- sets[keep]

    attr(M, "split")  <- sets          # modalities coded 1 in each column
    attr(M, "type")   <- type[k]
    attr(M, "levels") <- lev
    M
  })
  names(out) <- var_names
  out
}


## ------------------------------------------------------------------
## Example
## ------------------------------------------------------------------
# set.seed(1)
# n <- 500
# X_cont <- matrix(rnorm(n * 3), n, 3, dimnames = list(NULL, paste0("X", 1:3)))
# X_cat  <- data.frame(
#   region = sample(c("North", "Centre", "South"), n, replace = TRUE),
#   stage  = factor(sample(c("I", "II", "III", "IV"), n, replace = TRUE),
#                   levels = c("I", "II", "III", "IV"), ordered = TRUE),
#   smoker = sample(c("no", "yes"), n, replace = TRUE))
#
# X_list <- c(make_cutoff_design(X_cont, quantiles = c(0.25, 0.50, 0.75)),
#             make_categorical_design(X_cat,
#                                     type = c("partition", "ordinal", "onehot"),
#                                     min_n = 20))
# sapply(X_list, colnames)
# # $region "{North}" "{South}" "{North,South}"   <- splits vs "Centre" (1st level)
# # $stage  ">I" ">II" ">III"
# # $smoker "=yes"
#
# # BART needs a numeric matrix: ordinal -> integer codes (keeps the order),
# # nominal -> one dummy per level
# X_bart <- cbind(X_cont,
#                 stage = as.integer(X_cat$stage),
#                 model.matrix(~ region - 1, data = X_cat),
#                 smoker = as.numeric(X_cat$smoker == "yes"))
# fit <- gibbs_bcf_spike_slab(Y, Z, X_bart, X_list, mcid = 0.8, p_exceed = 0.5, ...)
