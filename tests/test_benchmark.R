# Algebra and design checks with fixed coefficients. No regression is fitted.
library(data.table)
source("R/extensions/parametric_gcomp.R")
eta <- c(-2, -.3, 0, 1)
base <- c(-4, -2, -3, -1)
trt <- c(.3, -.4, .8, .2)
g <- gcomp_components(eta, base, trt)
h <- 1e-5
fd <- function(a,b) (a$rd-b$rd)/(2*h)
check <- function(x,y) stopifnot(isTRUE(all.equal(x,y,tolerance=1e-8)))
check(g$rd, g$shifted-g$natural)
check(g$q, 2*g$e/(1+g$e))
check(g$grad_e, fd(gcomp_components(eta+h,base,trt), gcomp_components(eta-h,base,trt)))
check(g$grad_base, fd(gcomp_components(eta,base+h,trt), gcomp_components(eta,base-h,trt)))
check(g$grad_treatment, fd(gcomp_components(eta,base,trt+h), gcomp_components(eta,base,trt-h)))
stopifnot(all(gcomp_components(eta,base,trt,1)$rd==0))

# In year one, PSU totals are -3/8, 3/8, and zero (empty domain).
# In year two, the singleton PSU has zero within-round deviation.
d <- data.table(year=c(1,1,2), psu=c("A","B","D"), strata=c("1a","1a","2a"))
frame <- rbind(d, data.table(year=1, psu="C", strata="1a"))
w <- c(1/8,3/8,1/2)
v <- gcomp_psu_variance(d, w, c(0,4,19), frame)
check(v$variance, 3*(3/8)^2)
stopifnot(v$df==2)
check(gcomp_psu_variance(d,w,c(10,14,9),frame)$variance, v$variance)
message("Parametric g-computation algebra and survey design checks passed.")
