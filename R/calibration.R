#' Process annotations into a segment list for calibration
#'
#' Extracts data segments from an accelerometry object according to
#' \code{annotations}, computes a robust mean per segment, and resolves the
#' target gravity vector for each segment following this priority:
#' \enumerate{
#'   \item If \code{label} resolves to a canonical face (via
#'     \code{.canon_face()}), \code{gvec} is derived from that canonical
#'     axis (scaled to magnitude \code{g}). Any user-supplied \code{gvec}
#'     for that row is ignored, with a message.
#'   \item Else, if the row supplies a \code{gvec} directly, it is
#'     normalised to magnitude \code{g} and used as-is.
#'   \item Else, \code{gvec} is left \code{NULL}, to be estimated from the
#'     data itself during calibration.
#' }
#'
#' @param acc An \code{aclrtm_accelerometry} object with axes x, y, and z.
#' @param annotations A data frame with at least columns \code{xmin} and
#'   \code{xmax}. May optionally include a \code{label} column (character)
#'   and/or a \code{gvec} list-column (each entry a length-3 numeric
#'   vector, or \code{NULL}).
#' @param g Gravitational acceleration magnitude used to scale resolved
#'   gvecs. Default 1.
#'
#' @returns A list, one element per valid annotation row, each a list with:
#'   \describe{
#'     \item{data}{The raw segment data (rows of \code{acc} within range).}
#'     \item{mean}{10%-trimmed mean of \code{data}, per axis.}
#'     \item{glabel}{Canonical face string (\code{"+x"}, \code{"-z"}, etc.)
#'       if resolvable, else \code{NA}.}
#'     \item{gvec}{Resolved target gravity vector (magnitude \code{g}), or
#'       \code{NULL} if it must be estimated from data during calibration.}
#'   }
#'
#' @export
process_annotations <- function(acc, annotations, g = 1) {

  axes <- c("x", "y", "z")
  missing <- setdiff(axes, colnames(acc))
  if (length(missing) != 0) {
    stop("process_annotations requires triaxial data. Columns x, y, and z ",
         "must be present in `acc`. Missing: ",
         paste0(missing, collapse = ", "),
         ".", call. = FALSE)
  }
  if (!all(c("xmin", "xmax") %in% names(annotations))) {
    stop("`annotations` must have at least columns xmin and xmax.",
         call. = FALSE)
  }

  has_label <- "label" %in% names(annotations)
  has_gvec  <- "gvec"  %in% names(annotations)

  sr <- attr(acc, "sampling_rate")
  st <- attr(acc, "start_time")
  time_stamp <- if (is.null(sr)) {
    seq_len(nrow(acc))
  } else {
    seq(0, by = 1 / sr, length.out = nrow(acc))
  }

  canon_axis <- list(
    "+x" = c(1, 0, 0), "-x" = c(-1, 0, 0),
    "+y" = c(0, 1, 0), "-y" = c(0, -1, 0),
    "+z" = c(0, 0, 1), "-z" = c(0, 0, -1)
  )

  n   <- nrow(annotations)
  out <- vector("list", n)

  for (i in seq_len(n)) {
    r <- annotations[i, ]

    if (!is.numeric(r$xmin) || !is.numeric(r$xmax) || r$xmin > r$xmax) {
      warning("Invalid xmin/xmax for annotation ", i, ". Skipping.",
              call. = FALSE)
      next
    }

    idx <- which(time_stamp >= r$xmin & time_stamp <= r$xmax)
    if (length(idx) == 0L) {
      warning("No data found for annotation ", i, ". Skipping.",
              call. = FALSE)
      next
    }

    seg <- acc[idx, axes, drop = FALSE]
    m   <- apply(seg, 2L, mean, trim = 0.1)

    glabel <- NULL
    if (has_label && !is.na(r$label)) {
      canon <- .canon_face(r$label)
      if (!is.na(canon)) glabel <- canon
    }

    user_gvec <- if (has_gvec) annotations$gvec[[i]] else NULL
    gvec <- NULL

    if (!is.null(glabel)) {
      gvec <- canon_axis[[glabel]] * g
      if (!is.null(user_gvec)) {
        message("Annotation ", i, ": canonical label \"", glabel,
                "\" present; supplied gvec ignored, using label-derived gvec.")
      }
    } else if (!is.null(user_gvec)) {
      nrm <- sqrt(sum(user_gvec^2))
      if (nrm < 1e-12) {
        warning("Annotation ", i, ": supplied gvec has ~zero norm; ignoring.",
                call. = FALSE)
      } else {
        gvec <- user_gvec / nrm * g
      }
    }

    out[[i]] <- list(data = seg, mean = m, glabel = glabel, gvec = gvec)
  }

  out[!vapply(out, is.null, logical(1))]
}


#' Build the least-squares design matrix and observation vector
#'
#' Generalises the diagonal-only assembler to optionally include
#' off-diagonal (misalignment) terms and/or a bias term.
#'
#' @param rows A list of \code{list(gvec = c(gx,gy,gz), m = c(ax,ay,az))}.
#' @param nparam Number of paramaters to be estimated.
#' @param diagonal_only If \code{TRUE}, fit only \code{diag(sx,sy,sz)}.
#'   If \code{FALSE}, fit a full 3x3 matrix.
#' @param estimate_bias If \code{TRUE}, include a bias term.
#'
#' @returns A list with \code{A} (design matrix) and \code{y} (observations).
#' @noRd
.assemble_ls <- function(rows, nparam, diagonal_only, estimate_bias) {

  n <- length(rows)

  if (estimate_bias) {
    idx_bias <- nparam - (2:0)
  }

  A <- matrix(0, nrow = n * 3L, ncol = nparam)
  y <- numeric(n * 3L)

  for (i in seq_len(n)) {
    row <- rows[[i]]
    ridx <- (i - 1L) * 3L

    if (diagonal_only) {
      A[ridx + 1:3, 1:3] <- diag(row$gvec)
    } else {
      A[ridx + 1:3, 1:9] <- diag(3) %x% t(row$gvec)
    }

    if (estimate_bias) {
      A[ridx + 1:3, idx_bias] <- diag(3)
    }

    y[ridx + 1:3] <- row$m
  }

  list(A = A, y = y)
}

#' Parameter map for the sphere fit
#'
#' Builds the parameterisation and returns thenumber of free parameters,
#' their starting values, and an unpacking function that
#' maps a parameter vector back to \code{K} and \code{b}.
#'
#' @param diagonal_only Logical. If true, estimates \eqn{S} only, else
#'   \eqn{K = SM}. See details. Ignored if `method = "xu"`.
#' @param estimate_bias Logical. Whether to estimate a bias
#'   vector. Ignored if `method = "xu"`.
#'
#' @returns A list with \code{npar}, \code{par0}, \code{unpack(par)}.
#' @noRd
.sphere_parmap <- function(diagonal_only, symmetric_K, estimate_bias) {

  if (diagonal_only) {
    nk      <- 3L
    k0      <- rep(1, 3)
    build_K <- function(p) diag(p, 3L)
  } else if (symmetric_K) {
    nk      <- 6L
    ut      <- upper.tri(diag(3), diag = TRUE)
    k0      <- diag(3)[ut]
    build_K <- function(p) {
      K <- matrix(0, 3L, 3L)
      K[ut] <- p
      K[lower.tri(K)] <- t(K)[lower.tri(K)]
      K
    }
  } else {
    nk      <- 9L
    k0      <- as.vector(diag(3))
    build_K <- function(p) matrix(p, nrow = 3L, byrow = TRUE)
  }

  nb <- if (estimate_bias) 3L else 0L

  unpack <- function(par) {
    list(
      K = build_K(par[seq_len(nk)]),
      b = if (estimate_bias) par[nk + 1:3] else rep(0, 3)
    )
  }

  list(npar = nk + nb, par0 = c(k0, rep(0, nb)), unpack = unpack)
}

#' Objective for the sphere fit (function factory)
#'
#' @param pm Output of \code{.sphere_parmap()}.
#' @param dat n x 3 matrix of observations.
#' @param g Target norm.
#' @returns \code{function(par, ...)}: sum of squared norm residuals of
#'   \eqn{K^{-1}(m - b)}; \code{Inf} if K is singular.
#' @noRd
.sphere_objective <- function(pm, dat, g) {
  dat_t <- t(dat)
  function(par, ...) {
    kb <- pm$unpack(par)
    tryCatch(
      sum((sqrt(colSums(solve(kb$K, dat_t - kb$b)^2)) - g)^2),
      error = function(e) Inf
    )
  }
}

#' Generic iterative affine calibration (diagonal or full misalignment)
#'
#' @param seg_list Output of \code{process_annotations()} (or equivalent
#'   list with \code{$mean} and optionally \code{$gvec} per element).
#' @param g Gravitational acceleration magnitude.
#' @param diagonal_only Logical. Fit \code{M = diag(sx,sy,sz)} only, or a
#'   full 3x3 misalignment matrix.
#' @param estimate_bias Logical. Whether to fit a bias vector.
#' @param max_iter Maximum number of iterations.
#' @param tol Convergence tolerance on max absolute parameter change.
#' @param verbose If true, prints information for each iteration.
#'
#' @returns A named list with \code{M}, \code{Minv}, \code{bias},
#'   \code{seg_means}, \code{iters}, \code{dP_hist}.
#' @noRd
.cal_ls <- function(seg_list, g, diagonal_only, estimate_bias,
                    max_iter, tol, verbose) {

  n <- length(seg_list)
  nparam <- if (diagonal_only) 3L else 9L
  if (estimate_bias) nparam <- nparam + 3

  if (n < ceiling(nparam/3)) {
    stop("Insufficient segments for calibration (need at least ",
    ceiling(nparam/3), " got ", n, ").", call. = FALSE)
  }

  K <- diag(3)
  b <- rep(0, 3)

  fixed_gvec <- lapply(seg_list, function(s) s$gvec)  # NULL where unknown

  it_done <- 0L
  converged <- FALSE

  rows <- vector("list", n)
  for (i in seq_len(n)) {
    rows[[i]] <- list(gvec = fixed_gvec[[i]], m = seg_list[[i]]$mean)
  }
  free_idx <- which(vapply(fixed_gvec, is.null, logical(1)))

  for (it in seq_len(max_iter)) {
    for (i in free_idx) {
      mcorr <- solve(K, rows[[i]]$m - b)
      nrm   <- sqrt(sum(mcorr^2)) + 1e-12
      rows[[i]]$gvec <- mcorr / nrm * g
    }

    asmb <- .assemble_ls(rows, nparam, diagonal_only, estimate_bias)
    fit  <- qr.solve(asmb$A, asmb$y)

    if (diagonal_only) {
      scales_new <- fit[1:3]
      b_new      <- if (estimate_bias) fit[4:6] else rep(0, 3)
      K_new      <- diag(scales_new)
    } else {
      K_new <- matrix(fit[1:9], nrow = 3L, byrow = TRUE)
      b_new <- if (estimate_bias) fit[10:12] else rep(0, 3)
    }

    dP      <- max(abs(c(as.vector(K_new - K), b_new - b)))
    it_done <- it

    if (verbose) {
      message(sprintf("  [LS] iter %4d: dP = %.4e", it, dP))
    }

    K <- K_new
    b <- b_new
    if (dP < tol) { converged <- TRUE; break }
  }

  status <- if (converged) "converged" else "max_iter reached"

  if (verbose) message("  [LS] ", status, " after ", it_done, " iterations")

  S <- diag(apply(K, 1, function(.x) sqrt(sum(.x^2))))
  M <- solve(S) %*% K


  list(
    S         = S,
    M         = M,
    b         = b,
    iters     = it_done,
    converged = converged,
    status    = status,
    beta_deg  = NA
  )
}


#' Xu et al. (2021) six-position closed-form calibration branch
#'
#' Requires all six canonical faces (\code{+x,-x,+y,-y,+z,-z}) to be
#' present via \code{$glabel} in \code{seg_list}. Estimates scale factors,
#' full misalignment, bias, and platform tilt \code{beta}.
#'
#' @inheritParams .cal_ls
#' @returns A named list matching the original \code{cal_xu()} output shape.
#' @noRd
.cal_xu <- function(seg_list, g, max_iter, tol, verbose) {

  required_faces <- c("+x", "-x", "+y", "-y", "+z", "-z")

  face_means <- list()
  for (s in seg_list) {
    if (!is.null(s$glabel) && s$glabel %in% required_faces) {
      face_means[[s$glabel]] <- c(face_means[[s$glabel]], list(s$mean))
    }
  }

  missing_faces <- setdiff(required_faces, names(face_means))
  if (length(missing_faces) > 0L) {
    stop(
      "estimate_tilt = TRUE requires all six canonical faces. Missing: ",
      paste(missing_faces, collapse = ", "), "\n",
      "Found faces: ", paste(sort(names(face_means)), collapse = ", "),
      call. = FALSE
    )
  }

  Vxu <- .avg_face(face_means[["+x"]])
  Vxd <- .avg_face(face_means[["-x"]])
  Vyu <- .avg_face(face_means[["+y"]])
  Vyd <- .avg_face(face_means[["-y"]])
  Vzu <- .avg_face(face_means[["+z"]])
  Vzd <- .avg_face(face_means[["-z"]])

  Vx1 <- (Vxu - Vxd) / 2;  Vx2 <- (Vxu + Vxd) / 2
  Vy1 <- (Vyu - Vyd) / 2;  Vy2 <- (Vyu + Vyd) / 2
  Vz1 <- (Vzu - Vzd) / 2;  Vz2 <- (Vzu + Vzd) / 2

  gL <- as.double(g)

  beta <- t_xy <- t_xz <- t_yx <- t_yz <- t_zx <- t_zy <- 0
  SFx  <- SFy  <- SFz  <- 1
  bx   <- by   <- bz   <- 0

  X_prev  <- rep(0, 13)
  iters   <- 0L
  converged <- FALSE
  status    <- "max_iter reached"

  for (it in seq_len(max_iter)) {
    iters <- it
    cb <- cos(beta)
    sb <- sin(beta)

    denom_x <- gL * cb * cos(t_xy) * cos(t_xz)
    denom_y <- gL * cb * cos(t_yx) * cos(t_yz)
    denom_z <- gL * cb * cos(t_zx) * cos(t_zy)

    if (abs(denom_x) < 1e-15 || abs(denom_y) < 1e-15 || abs(denom_z) < 1e-15) {
      warning("Near-zero denominator at iteration ", it, ". Aborting.",
              call. = FALSE)
      status <- "near-zero denominator"
      break
    }

    SFx <- Vx1[1L] / denom_x
    SFy <- Vy1[2L] / denom_y
    SFz <- Vz1[3L] / denom_z

    bx <- Vx2[1L] - gL * SFx * sb * sin(t_xz)
    by <- Vy2[2L] - gL * SFy * sb * cos(t_yx) * sin(t_yz)
    bz <- Vz2[3L] + gL * SFz * sb * cos(t_zy) * sin(t_zx)

    t_yx <- asin(Vz1[2L] / (gL * SFy * cb))
    t_zy <- asin(Vx1[3L] / (gL * SFz * cb))
    t_xz <- asin(Vy1[1L] / (gL * SFx * cb))

    d_xy <- -gL * SFx * cb * cos(t_xz)
    d_yz <- -gL * SFy * cb * cos(t_yx)
    d_zx <- -gL * SFz * cb * cos(t_zy)

    if (abs(d_xy) > 1e-15) t_xy <- asin(Vz1[1L] / d_xy)
    if (abs(d_yz) > 1e-15) t_yz <- asin(Vx1[2L] / d_yz)
    if (abs(d_zx) > 1e-15) t_zx <- asin(Vy1[3L] / d_zx)

    d_sv1 <-  gL * SFy * cos(t_yx) * cos(t_yz)
    d_sv2 <- -gL * SFx * cos(t_xy) * cos(t_xz)

    sv <- 0
    if (abs(d_sv1) > 1e-15) sv <- sv + (Vx2[2L] - by) / d_sv1
    if (abs(d_sv2) > 1e-15) sv <- sv + (Vy2[1L] - bx) / d_sv2
    if (abs(d_sv1) > 1e-15) sv <- sv + (Vz2[2L] - by) / d_sv1

    beta <- asin(sv / 3)

    X_curr <- c(SFx, SFy, SFz, bx, by, bz,
                t_xy, t_xz, t_yx, t_yz, t_zx, t_zy, beta)

    e0      <- max(abs(X_curr - X_prev))
    if (verbose) {
      message(sprintf("  [Xu] iter %4d: deltaP = %.4e", it, e0))
    }

    if (e0 < tol) { converged <- TRUE; status <- "converged"; break }

    X_prev <- X_curr
  }

  if (verbose) message("  [Xu] ", status, " after ", iters, " iterations")

  A_sb <- matrix(c(
    cos(t_xy) * cos(t_xz),  sin(t_xz), -cos(t_xz) * sin(t_xy),
    -cos(t_yx) * sin(t_yz),  cos(t_yx) * cos(t_yz),  sin(t_yx),
    sin(t_zy), -cos(t_zy) * sin(t_zx),  cos(t_zx) * cos(t_zy)
  ), nrow = 3L, byrow = TRUE)

  S    <- diag(c(SFx, SFy, SFz))
  M    <- A_sb
  bias <- unname(c(bx, by, bz))

  .deg <- function(r) r * 180 / pi

  list(
    S         = S,               # scaling factor matrix
    M         = M,               # misalignment matrix
    b         = bias,            # bias vector
    iters     = iters,
    converged = converged,
    status    = status,
    beta_deg  = unname(.deg(beta))
  )
}

#' Spherical calibration
#'
#' @param seg_list Either a list of segments (only \code{$mean} is used) or a
#'   numeric matrix / data.frame with 3 columns (one row per sample).
#' @param symmetric_K Constrain K to be symmetric (ignored if
#'   \code{diagonal_only = TRUE}).
#' @param optim_args Named list of arguments passed to \code{stats::optim()}.
#'   Overrides the defaults; \code{control} is merged, not replaced.
#' @inheritParams .cal_ls
#' @returns A named list matching the output shape of the other branches.
#' @noRd
.cal_sphere <- function(seg_list, g, diagonal_only, estimate_bias,
                        symmetric_K, max_iter, tol, verbose,
                        optim_args = list()) {

  if (is.matrix(seg_list) || is.data.frame(seg_list)) {
    dat <- as.matrix(seg_list)
  } else {
    has_ref <- vapply(seg_list,
                      function(s) !is.null(s$gvec) || !is.null(s$glabel),
                      logical(1))
    if (any(has_ref)) {
      ids <- if (!is.null(names(seg_list))) names(seg_list)[has_ref] else which(has_ref)
      message("Segment(s) ", paste(ids, collapse = ", "),
              " have a defined `gvec`/`glabel`, which is ignored when ",
              "method = \"sphere\".")
    }
    dat <- t(vapply(seg_list, function(s) s$mean, numeric(3)))
  }

  if (!is.numeric(dat) || ncol(dat) != 3L) {
    stop("Sphere calibration needs a numeric input with 3 columns.",
         call. = FALSE)
  }

  pm <- .sphere_parmap(diagonal_only, symmetric_K, estimate_bias)

  if (nrow(dat) < pm$npar) {
    stop("Insufficient observations for sphere calibration (need at least ",
         pm$npar, ", got ", nrow(dat), ").", call. = FALSE)
  }

  args <- utils::modifyList(
    list(par     = pm$par0,
         fn      = .sphere_objective(pm, dat, g),
         control = list(maxit = max_iter, reltol = tol)),
    optim_args
  )
  fit <- do.call(stats::optim, args)

  if (fit$convergence != 0L) {
    warning("optim() did not converge (code ", fit$convergence, ")",
            if (!is.null(fit$message)) paste0(": ", fit$message),
            call. = FALSE)
  }

  kb <- pm$unpack(fit$par)
  K  <- kb$K

  # Sign flips are orthogonal transforms, hence equally good fits:
  # map to the positive (definite) representative where it is unique.
  if (diagonal_only) {
    # diagonal is easy: absolute values
    K <- abs(K)
  } else if (symmetric_K) {
    # symmetric K branch: map to the positive-definite (no-rotation) solution.
    ed <- eigen(K, symmetric = TRUE)
    K  <- ed$vectors %*% diag(abs(ed$values)) %*% t(ed$vectors)
  } else if (det(K) < 0) {
    # full K: flip one axis. The rotation of K is arbitrary anyway when
    # symmetric_K = FALSE.
    K <- K %*% diag(c(-1,))
  }

  S <- diag(sqrt(rowSums(K^2)))
  M <- solve(S) %*% K

  iters <- unname(fit$counts["function"])
  if (verbose) {
    message(sprintf("  [sphere] %d free parameters, final objective = %.4e",
                    pm$npar, fit$value))

    message("  [sphere] optim finished after ", iters, " function evaluations")
  }

  converged <- fit$convergence == 0L
  status <- if (converged) "converged"
  else if (fit$convergence == 1L) "max_iter reached"
  else if (!is.null(fit$message)) fit$message
  else paste("optim() code", fit$convergence)
  if (!converged) warning("optim() did not converge: ", status, call. = FALSE)

  list(
    S         = S,
    M         = M,
    b         = kb$b,
    iters     = iters,
    converged = converged,
    status    = status,
    beta_deg  = NA
  )
}

#' Calibration parameter estimation
#'
#' Estimates calibration parameters for triaxial accelerometer devices.
#'
#' @param seg_list A list as returned by `process_annotations()`: each
#'   element a list with `$data`, `$mean`, optionally
#'   `$glabel` and/or `$gvec`. For `method = "sphere"` only, may also be a
#'   numeric matrix (or data.frame) with 3 columns.
#' @param g Gravitational acceleration magnitude.
#' @param method One of `"ls"`, `"xu"`, or `"sphere"`. See details.
#' @param diagonal_only Logical. If true, estimates \eqn{K = SM}, else
#'   \eqn{S} only. See details. Ignored if `method = "xu"`.
#' @param estimate_bias Logical. Whether to estimate a bias
#'   vector. Ignored if `method = "xu"`.
#' @param symmetric_K Logical. Only used when `method = "sphere"` and
#'   `diagonal_only = FALSE`. If `TRUE`, constrains K to be
#'   symmetric. See details.
#' @param estimate_tilt Deprecated. Use `method` instead.
#' @param optim_args Named list of arguments passed to `stats::optim()`.
#'   Only used by `method = "sphere"`.
#' @param max_iter Maximum number of iterations.
#' @param tol Convergence tolerance.
#' @param verbose If TRUE, prints information for each iteration.
#'
#' @returns A named list with:
#'   \itemize{
#'     \item{S: the scaling factor diagonal matrix}
#'     \item{M: the misalignment matrix}
#'     \item{b: the bias vector}
#'     \item{iters: number of iterations}
#'     \item{converged: boolean}
#'     \item{status: convergence message}
#'     \item{beta_deg: tilt of the platform (for `method = "xu"`)}
#'   }
#'
#' @details
#' The calibration model assumes that, at each static orientation (segment),
#' the mean measured acceleration vector \eqn{m} relates to the true
#' gravitational vector \eqn{g} following:
#' \deqn{m = S M g + b}
#' where \eqn{S} is a diagonal matrix of per-axis scale factors, \eqn{M}
#' is a 3x3 matrix capturing cross-axis
#' misalignment/coupling, and \eqn{b} is a constant bias (offset) vector.
#' The least-squares fit used estimates \eqn{S} and \eqn{M} jointly
#' as a single 3x3 matrix \eqn{K = SM}. K is then decomposed post-hoc by:
#' \deqn{S = \mathrm{diag}(\|K_1\|, \|K_2\|, \|K_3\|)}
#' \deqn{M = S^{-1} K}
#' where \eqn{\|K_r\|} denotes the Euclidean norm of the \eqn{r}-th row of
#' \eqn{K}. Under this decomposition
#' \eqn{S} captures the per-axis sensitivity (gain), and
#' \eqn{M} captures the direction each axis effectively measures along
#' (i.e. purely the misalignment). When
#' `diagonal_only = TRUE`, \eqn{K} is constrained to be
#' diagonal. In this
#' case \eqn{S = K} and \eqn{M} reduces to the identity matrix.
#'
#' For segments where the true orientation of \eqn{g} relative to the
#' device is known (e.g. supplied directly via `gvec`, or inferred from
#' `glabel`), `gvec` is treated as
#' fixed. For segments where the orientation is unknown, `gvec` is
#' treated as a free unit vector and is
#' estimated jointly with the calibration parameters via iterations.
#'
#' When `method = "xu"`, instead of using a least-square fit,
#' parameters will be estimated using the closed-form calibration
#' of Xu et al. (2021). This calibration requires at least six segments,
#' all segments must have `glabel`, and all six "pure" orientations
#' must be present.
#'
#' When `method = "sphere"`, \eqn{K} and \eqn{b} are found by minimising
#' \eqn{\sum_i (\|K^{-1}(m_i - b)\| - g)^2}.
#' `gvec`/`glabel` are ignored. If `seg_list` is a list, only the segment
#' means are used; if it is a matrix, every row is used.
#'
#' **Rotational ambiguity of the sphere fit.** The sphere fit only constrains
#' the norm of the corrected vectors, so when a full \eqn{K} is estimated
#' (`diagonal_only = FALSE`), all rotations of it fit the data
#' equally well (i.e. \eqn{K} and \eqn{KR} are equally valid solutions
#' for any rotation \eqn{R}). While \eqn{S} and \eqn{b} are
#' unaffected, and so are the angles between the sensing axes, the
#' orientation of \eqn{M} relative to the device frame cannot be recovered. As a
#' consequence, compared to a fit with known reference orientations
#' (`method = "ls"` with `gvec`/`glabel`, or `method = "xu"`), the calibrated
#' data will generally appear rotated, e.g. an axis expected to read 0 in a
#' "pure" orientation will not. `symmetric_K = TRUE` resolves the ambiguity
#' by selecting the unique symmetric \eqn{K} (i.e. the solution with no rotational
#' component). This is a convention, not an estimate of the device's true \eqn{K},
#' which is generally not symmetric. `symmetric_K = FALSE` fits a full \eqn{K}
#' whose rotation is arbitrary and depends on the optimiser,
#' starting values and tolerance.
#' With `diagonal_only = TRUE` no ambiguity arises, at
#' the cost of ignoring cross-axis terms. Sensor orientation should be handled
#' by a separate frame-alignment step (see [rotation_to_align()] and
#' [apply_rotation()]).
#'
#' @references Xu, T., Xu, X., Xu, D., Zhao, H., 2021. A Novel Calibration
#' Method Using Six Positions for MEMS Triaxial Accelerometer. IEEE
#' Transactions on Instrumentation and Measurement 70, 1-11.
#' https://doi.org/10.1109/TIM.2020.3026024
#'
#' @export
cal_accel <- function(seg_list,
                      g = 1,
                      method = c("ls", "xu", "sphere"),
                      diagonal_only = FALSE,
                      estimate_bias = TRUE,
                      symmetric_K = TRUE,
                      estimate_tilt = FALSE,
                      optim_args = list(),
                      max_iter = 500L,
                      tol = 1e-8,
                      verbose = FALSE) {

  method <- match.arg(method)

  if (estimate_tilt) {
    warning("`estimate_tilt` is deprecated; use method = \"xu\".",
            call. = FALSE)
    method <- "xu"
  }

  if (!is.list(optim_args) || is.data.frame(optim_args)) {
    stop("`optim_args` must be a named list.", call. = FALSE)
  }
  if (length(optim_args) > 0L && method != "sphere") {
    warning("`optim_args` is only used when method = \"sphere\".",
            call. = FALSE)
  }

  if ((is.matrix(seg_list) || is.data.frame(seg_list)) && method != "sphere") {
    stop("A matrix input is only supported with method = \"sphere\". ",
         "Use a list of segments for method = \"", method, "\".",
         call. = FALSE)
  }

  if (method == "xu") {
    if (diagonal_only || !estimate_bias) {
      warning(
        "method = \"xu\" runs the Xu six-position calibration, ",
        "which always estimates scale, full misalignment, bias, and tilt ",
        "jointly. `diagonal_only` and `estimate_bias` are ignored.",
        call. = FALSE
      )
    }
    return(.cal_xu(seg_list, g = g, max_iter = max_iter,
                   tol = tol, verbose = verbose))
  }

  if (method == "sphere") {
    return(.cal_sphere(seg_list,
                       g             = g,
                       diagonal_only = diagonal_only,
                       estimate_bias = estimate_bias,
                       symmetric_K   = symmetric_K,
                       max_iter      = max_iter,
                       tol           = tol,
                       verbose       = verbose,
                       optim_args    = optim_args))
  }

  .cal_ls(seg_list,
          g = g,
          diagonal_only = diagonal_only,
          estimate_bias = estimate_bias,
          max_iter = max_iter,
          tol = tol,
          verbose = verbose)
}
