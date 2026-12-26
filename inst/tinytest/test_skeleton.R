#!/usr/bin/r -t
#
# Copyright (C) 2026  Douglas Bates, Dirk Eddelbuettel and Romain Francois
#
# This file is part of RcppEigen
#
# RcppEigen is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 2 of the License, or
# (at your option) any later version.
#
# RcppEigen is distributed in the hope that it will be useful, but
# WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with RcppEigen.  If not, see <http://www.gnu.org/licenses/>.

library(RcppEigen)

## arguments of package.skeleton() also work when pkgKitten is installed
path <- tempfile()
dir.create(path)
skeleton <- function(...) {             # called from the global environment as at the prompt
    args <- list(..., path = path, example_code = FALSE)
    suppressMessages(do.call(RcppEigen.package.skeleton, args, envir = globalenv()))
}

env <- new.env()
env$double_it <- function(x) 2 * x
skeleton("fromList", list = "double_it", environment = env)
expect_true(file.exists(file.path(path, "fromList", "R", "double_it.R")))

code <- file.path(path, "triple_it.R")
writeLines("triple_it <- function(x) 3 * x", code)
skeleton("fromFile", code_files = code)
expect_true(file.exists(file.path(path, "fromFile", "R", "triple_it.R")))

skeleton("noForce", force = FALSE)
expect_true(file.exists(file.path(path, "noForce", "DESCRIPTION")))
