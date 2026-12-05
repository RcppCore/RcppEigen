
// RcppEigen.h: Rcpp/Eigen glue
//
// Copyright (C)  2011-2026  Douglas Bates, Dirk Eddelbuettel and Romain Francois
//
// This file is part of RcppEigen.
//
// RcppEigen is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 2 of the License, or
// (at your option) any later version.
//
// RcppEigen is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with RcppEigen.  If not, see <http://www.gnu.org/licenses/>.

#ifndef RcppEigen__RcppEigen__h
#define RcppEigen__RcppEigen__h

// Cf issue #142, and possible escalation to error in a release from now
#if defined(Rcpp_hpp) && !defined(COMPILING_RCPPEIGEN)
    // not making this an error yet
    //#error "The file 'Rcpp.h' should not be included. Please correct to include only 'RcppEigen.h'."
    #pragma message "The file 'Rcpp.h' should not be included. Please correct to include only 'RcppEigen.h'. See issue #142 for details."
#endif

#include <RcppEigenForward.h>
#include <Rcpp.h>
#include <RcppEigenWrap.h>

//#include <Eigen/Dense>
//#include <unsupported/Eigen/SparseExtra> // also includes Eigen/Sparse

#endif
