#define EIGEN_DEFAULT_TO_ROW_MAJOR
#include <RcppEigen.h>

// [[Rcpp::depends(RcppEigen)]]

// [[Rcpp::export]]
Rcpp::List wrap_default_row_major() {
    Eigen::Matrix<double, 2, 3> matrix;
    matrix << 1, 2, 3,
              4, 5, 6;
    Eigen::Matrix<double, 1, 3> row;
    row << 7, 8, 9;
    Eigen::Matrix<double, 3, 1> column;
    column << 10, 11, 12;
    Eigen::Matrix<double, 2, 3, Eigen::ColMajor> col_major(matrix);

    return Rcpp::List::create(Rcpp::Named("matrix") = matrix,
                              Rcpp::Named("row") = row,
                              Rcpp::Named("column") = column,
                              Rcpp::Named("col_major") = col_major);
}
