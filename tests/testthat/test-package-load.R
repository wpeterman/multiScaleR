# What library(multiScaleR) loads, checked in a fresh R process. exactextractr
# and AICcmodavg, with the raster, sp, and VGAM packages they bring, load on
# first use; nlme and survival load with multiScaleR (R/zzz.R) so that
# restored gls(), lme(), and coxph() fits keep their methods.
test_that("library(multiScaleR) loads nlme and survival but not exactextractr or AICcmodavg", {
  skip_on_cran()
  path <- getNamespaceInfo(asNamespace("multiScaleR"), "path")
  # pkgload::load_all() loads every Imports package, whatever NAMESPACE says,
  # so only an installed build shows what library() loads.
  skip_if_not(file.exists(file.path(path, "R", "multiScaleR.rdb")),
              "multiScaleR is loaded from source")
  cluster <- parallel::makePSOCKcluster(1L)
  on.exit(parallel::stopCluster(cluster))
  attach_and_list <- function(libraries, path) {
    .libPaths(libraries)
    library("multiScaleR", lib.loc = dirname(path), character.only = TRUE)
    loadedNamespaces()
  }
  environment(attach_and_list) <- baseenv()
  loaded <- parallel::clusterCall(cluster, attach_and_list, .libPaths(), path)[[1L]]

  expect_true("multiScaleR" %in% loaded)
  expect_false(any(c("exactextractr", "raster", "sp", "AICcmodavg", "VGAM") %in% loaded))
  for (pkg in c("nlme", "survival")) {
    if (requireNamespace(pkg, quietly = TRUE)) expect_true(pkg %in% loaded)
  }
})
