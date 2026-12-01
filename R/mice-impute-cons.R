####### Functions of CMICE
####### For data imputation
####### Updated: 2025/05/08




################################################################################
#########           METHOD CMICE -  PREDICTION  CONSTRAINS            ##########
################################################################################




### Data augmentation (White, Daniel and Royston 2010), as in mice:::augment()
.cmice_augment <- function(y, ry, x, wy, maxcat = 50) {
  icod <- sort(unique(unclass(y)))
  k <- length(icod)
  if (k > maxcat) stop("Maximum number of categories (", maxcat, ") exceeded")
  p <- ncol(x)
  if (p == 0) return(list(y = y, ry = ry, x = x, wy = wy, w = rep(1, length(y))))
  if (sum(!ry) == 1) return(list(y = y, ry = ry, x = x, wy = wy, w = rep(1, length(y))))

  mean <- apply(x, 2, mean, na.rm = TRUE)
  sd   <- sqrt(apply(x, 2, var, na.rm = TRUE))
  minx <- apply(x, 2, min, na.rm = TRUE)
  maxx <- apply(x, 2, max, na.rm = TRUE)
  nr <- 2 * p * k
  a <- matrix(mean, nrow = nr, ncol = p, byrow = TRUE)
  b <- matrix(rep(c(rep.int(c(0.5, -0.5), k), rep.int(0, nr)), length = nr * p),
              nrow = nr, ncol = p, byrow = FALSE)
  cc <- matrix(sd, nrow = nr, ncol = p, byrow = TRUE)
  d <- a + b * cc
  d <- pmax(matrix(minx, nrow = nr, ncol = p, byrow = TRUE), d, na.rm = TRUE)
  d <- pmin(matrix(maxx, nrow = nr, ncol = p, byrow = TRUE), d, na.rm = TRUE)
  e <- rep(rep(icod, each = 2), p)

  dimnames(d) <- list(paste0("AUG", seq_len(nrow(d))), dimnames(x)[[2]])
  xa  <- rbind.data.frame(x, d)
  ya  <- if (is.factor(y)) as.factor(levels(y)[c(y, e)]) else c(y, e)
  rya <- c(ry, rep.int(TRUE, nr))
  wya <- c(wy, rep.int(FALSE, nr))
  wa  <- c(rep.int(1, length(y)), rep.int((p + 1) / nr, nr))
  list(y = ya, ry = rya, x = xa, w = wa, wy = wya)
}

#' Constrained Multiple Imputation: core (positional/global constraint) interface
#'
#' Imputes missing categorical values under structural constraints by fitting a
#' weighted multinomial model (\code{nnet::multinom}) on the observed and
#' augmented data, then zeroing the predicted probability of every constrained
#' (inadmissible) category before row-wise sampling.
#' \code{\link{mice.impute.cons_named}} checks the labels against
#' \code{levels(y)} before calling this function.
#'
#' Compatible with the standard \code{mice()} / \code{with()} / \code{pool()}
#' pipeline: register it as a custom \code{method} for the column to impute.
#'
#' @param y A vector to impute (factor or coercible to character).
#' @param ry Logical vector indicating observed (\code{TRUE}) vs missing
#'   (\code{FALSE}) entries of \code{y}.
#' @param x Predictor matrix (numeric or coercible via \code{as.matrix}).
#' @param wy Optional logical vector indicating which observations to impute;
#'   defaults to \code{!ry}.
#' @param nnet.maxit Maximum iterations for \code{nnet::multinom} (default 100).
#' @param nnet.trace Logical; passed to \code{nnet::multinom} to toggle fitting
#'   trace output (default \code{FALSE}).
#' @param constrain Optional vector of category labels that are structurally
#'   inadmissible for the imputed observations. Matched against the category
#'   labels of \code{y}; constrained categories receive zero probability before
#'   sampling. \code{NULL} (the default) applies no constraint.
#' @param nnet.MaxNWts Maximum number of weights allowed in
#'   \code{nnet::multinom} (default 1500).
#' @param ... Additional arguments passed to \code{nnet::multinom}.
#'
#' @return A character vector of imputed values for the missing entries
#'   (length \code{sum(wy)}). Returns \code{NA_character_} for rows where the
#'   constraint set leaves no admissible category.
#'
#' @seealso \code{\link{mice.impute.cons_named}} for the named-category
#'   interface.
#'
#' @importFrom nnet multinom
#' @importFrom stats predict runif var
#' @export
mice.impute.cons <- function(y, ry, x, wy = NULL,
                             nnet.maxit = 100,
                             nnet.trace = FALSE,
                             constrain = NULL,
                             nnet.MaxNWts = 1500,
                             ...) {
  ### Checks
  if (is.null(wy)) wy <- !ry
  if (!any(wy)) return(y[wy]) # nothing to impute
  
  y_chr <- as.character(y)
  
  if (!is.null(constrain)) constrain <- as.character(constrain)
  
  if (!requireNamespace("nnet", quietly = TRUE)) {
    stop("Package 'nnet' is required for mice.impute.cons().")
  }
  
  ### Augment the data
  aug <- .cmice_augment(y_chr, ry, as.matrix(x), wy)
  
  x   <- aug$x
  y_c <- aug$y
  ry  <- aug$ry
  wy  <- aug$wy
  w   <- aug$w
  
  ### Outcome levels from the observed data
  y_obs <- y_c[ry]
  lev_all <- sort(unique(y_obs))
  
  ### One observed class only
  if (length(lev_all) == 1L) {
    if (!is.null(constrain) && lev_all %in% constrain) {
      return(rep(NA_character_, sum(wy)))
    }
    return(rep(lev_all, sum(wy)))
  }
  
  ### Multinomial model on the observed rows
  xy <- data.frame(y = factor(y_c, levels = lev_all), x, check.names = FALSE)
  
  if (ncol(x) == 0L) xy$int <- 1
  
  fit <- nnet::multinom(
    y ~ .,
    data    = xy[ry, , drop = FALSE],
    weights = w[ry],
    maxit   = nnet.maxit,
    trace   = nnet.trace,
    MaxNWts = nnet.MaxNWts,
    ...
  )
  
  ### Predicted probabilities for the rows to impute
  post <- predict(fit, newdata = xy[wy, , drop = FALSE], type = "probs")
  
  if (sum(wy) == 1L) {
    post <- matrix(post, nrow = 1L)
  }
  if (is.vector(post)) {
    # binary outcome: predict() returns P(second class)
    if (length(lev_all) != 2L) {
      stop("Unexpected post vector with non-binary outcome.")
    }
    post <- cbind(1 - post, post)
    colnames(post) <- lev_all
  } else {
    # align the columns with lev_all
    cn <- colnames(post)
    if (!is.null(cn)) {
      P <- matrix(0, nrow = nrow(post), ncol = length(lev_all))
      colnames(P) <- lev_all
      P[, intersect(lev_all, cn)] <- post[, intersect(lev_all, cn), drop = FALSE]
      post <- P
    } else {
      if (ncol(post) != length(lev_all)) {
        stop("Predicted probability matrix has unexpected dimension.")
      }
      colnames(post) <- lev_all
    }
  }
  
  ### Zero the excluded categories and renormalise
  if (!is.null(constrain) && length(constrain) > 0) {
    bad <- intersect(colnames(post), constrain)
    if (length(bad) > 0) post[, bad] <- 0
  }
  
  # rows left with no mass: uniform over the allowed categories
  rs <- rowSums(post)
  zero_rows <- which(rs <= 0)
  
  if (length(zero_rows) > 0) {
    allowed <- colnames(post)
    if (!is.null(constrain) && length(constrain) > 0) {
      allowed <- setdiff(allowed, intersect(allowed, constrain))
    }
    if (length(allowed) == 0L) {
      return(rep(NA_character_, sum(wy)))
    }
    post[zero_rows, ] <- 0
    post[zero_rows, allowed] <- 1 / length(allowed)
    rs <- rowSums(post)
  }
  
  post <- post / rs
  
  ### Draw one category per row
  draws <- apply(post, 1L, function(p) {
    sample(colnames(post), size = 1L, prob = p)
  })
  
  as.character(draws)
}

