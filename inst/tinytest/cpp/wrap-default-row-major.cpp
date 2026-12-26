#define EIGEN_DEFAULT_TO_ROW_MAJOR
#include <RcppEigen.h>

// [[Rcpp::depends(RcppEigen)]]

// [[Rcpp::export]]
Rcpp::List wrap_default_row_major() {
    // initialize by a data vector as 'command initialization'
    // following '<<' is by default always row-order
    double data[] = { 1, 2, 3, 4, 5, 6 };
    // because of the #define above this will be a row-major matrix
    Eigen::Matrix<double, 2, 3> matrix(data);
    Eigen::Matrix<double, 1, 3> row;
    row << 7, 8, 9;
    Eigen::Matrix<double, 3, 1> column;
    column << 10, 11, 12;
    Eigen::Matrix<double, 2, 3, Eigen::ColMajor> col_major(data);
    Eigen::Matrix<double, 2, 3, Eigen::RowMajor> row_major(data);

    return Rcpp::List::create(Rcpp::Named("matrix") = matrix,
                              Rcpp::Named("row") = row,
                              Rcpp::Named("column") = column,
                              Rcpp::Named("col_major") = col_major,
                              Rcpp::Named("row_major") = row_major);
}

// [[Rcpp::export]]
Rcpp::List as_default_row_major(SEXP x) {
    Eigen::MatrixXd matrix = Rcpp::as<Eigen::MatrixXd>(x);
    Eigen::ArrayXXd array = Rcpp::as<Eigen::ArrayXXd>(x);
    // element access is independent of the storage order
    return Rcpp::List::create(Rcpp::Named("matrix_21") = matrix(1, 0),
                              Rcpp::Named("array_21") = array(1, 0),
                              Rcpp::Named("matrix") = matrix,
                              Rcpp::Named("array") = array);
}
