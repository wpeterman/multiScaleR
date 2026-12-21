# exactextractr and AICcmodavg are called through `::`, so they load on first
# use. AICcmodavg used to load nlme and survival along with multiScaleR, and
# saved fits of their models came to rely on it. A gls() or lme() fit
# restored with readRDS() does not load nlme itself, so print(), logLik(), and
# predict() would not find its methods. Loading both here takes a few
# hundredths of a second. requireNamespace() skips a package that is not
# installed.
.onLoad <- function(libname, pkgname) {
  for (pkg in c("nlme", "survival")) requireNamespace(pkg, quietly = TRUE)
  invisible()
}
