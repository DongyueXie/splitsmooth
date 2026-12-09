# Wavelet filters (scaling coefficients h). Values are the exact doubles of
# wavethresh::filter.select(1, "DaubExPhase") and filter.select(8, "DaubLeAsymm"),
# so fits agree bit for bit with the validated implementation.
.wavelet_h <- function(wavelet) {
  switch(wavelet,
    haar = c(0.70710678118654746, 0.70710678118654746),
    sym8 = c(0.0018899503329009007, -0.00030292051455166417, -0.014952258336793822,
             0.0038087520140603582, 0.049137179673480712, -0.027219029916815855,
             -0.051945838107879248, 0.36444189483598555, 0.77718575169980997,
             0.48135965125923963, -0.061273359067913681, -0.14329423835106569,
             0.0076074873252853755, 0.031695087810347779, -0.00054213233163559005,
             -0.0033824159513597117),
    stop("unknown wavelet: ", wavelet))
}

# Transform plan for data length n: the transform length is N = 2^ceiling(log2 n).
.ndwt_plan <- function(n, wavelet) {
  if (n < 4L) stop("need at least 4 positions")
  J <- as.integer(ceiling(log2(n) - 1e-12))
  h <- .wavelet_h(wavelet); L <- length(h)
  g <- (-1)^(0:(L - 1L))*rev(h)          # quadrature mirror filter
  list(n = 2^J, J = J, h = h, g = g, L = L, wavelet = wavelet)
}
