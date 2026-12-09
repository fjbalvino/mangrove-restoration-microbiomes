#!/usr/bin/env Rscript
# Explicit setup only. The analysis launcher does not install packages.
repos <- c(CRAN='https://cloud.r-project.org')
required <- c(vegan='2.6-10', permute='0.9-7', diptest='0.77-1')
needs <- names(required)[vapply(names(required), function(p) {
  !requireNamespace(p, quietly=TRUE) || packageVersion(p) != package_version(required[[p]])
}, logical(1))]
if(length(needs)) {
  if(!requireNamespace('remotes', quietly=TRUE)) install.packages('remotes', repos=repos)
  for(p in needs) remotes::install_version(p, version=required[[p]], repos=repos,
                                           upgrade='never', dependencies=NA)
}
for(p in names(required)) {
  stopifnot(packageVersion(p) == package_version(required[[p]]))
  message(p, ' ', packageVersion(p))
}
if(getRversion() != '4.5.0') message('Reference R version: 4.5.0; current: ', getRversion(),
                                  '. Numerical benchmarks must pass.')
