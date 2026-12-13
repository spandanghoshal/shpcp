# shpcp: Change-Point Detection with the Shortest Hamiltonian Path
# Copyright (c) 2026 Spandan Ghoshal, Trisha Dawn, Angshuman Roy and Anil K. Ghosh.
# All rights reserved. Use is subject to the academic use licence in the file LICENSE;
# copying, redistribution or modification requires the authors' written permission.

#' shpcp: change-point detection with the shortest Hamiltonian path
#'
#' One function does the work: [shpcp()]. Give it a data matrix (rows are time points), a
#' distance matrix or a `dist` object, and it tests for a change, locates it and gives a
#' confidence set; with `method = "wbs"` it looks for several change-points. [shp_path()]
#' returns the path itself.
#'
#' @keywords internal
#' @useDynLib shpcp, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
