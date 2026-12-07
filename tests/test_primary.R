# Fixed probabilities exercise the estimand and weighting without fitting learners.
cohort <- data.table(year=c(2008,2008,2013),wt=c(3,1,1))
pred <- data.table(e=c(.2,.8,.5),m0=c(.01,.04,.06),m1=c(.03,.02,.1))
w <- c(3/8,1/8,1/2)
stopifnot(isTRUE(all.equal(weights_round(cohort),w)))
shift <- 2*pred$e/(1+pred$e)
want <- 1000*sum(w*(shift-pred$e)*(pred$m1-pred$m0))
curve <- incremental(cohort,pred,c(1,2))
stopifnot(curve$risk_difference_per_1000[1]==0,
          isTRUE(all.equal(curve$risk_difference_per_1000[2],want)))
frame <- data.table(year=2008,psu=c('a','b','c','d'),strata=c('h','h','h','s'))
# PSU c has no eligible birth. The singleton stratum keeps multiplier one.
m <- sap7_multipliers(frame[c(1L,2L,4L)],17L,frame)
full <- sap7_multipliers(frame,17L,frame)
stopifnot(identical(m,full[c(1L,2L,4L)]),sum(full[1:3])==3,m[3]==1)
stopifnot(identical(facility_code(c(11,21,34,41,98),2024),c(0L,1L,0L,1L,NA_integer_)))
message('Primary functional, survey resampling and delivery coding checks passed.')

# Verify file discovery against empty placeholders without reading any survey records.
local({
  path <- tempfile()
  dir.create(path)
  on.exit(unlink(path,recursive=TRUE))
  names <- as.vector(outer(c('BR','IR','KR'),c('53','6A','7B','8B'),function(rc,v) paste0('NG',rc,v,'FL.sav')))
  stopifnot(all(file.create(file.path(path,names))))
  manifest <- source_manifest(path)
  stopifnot(nrow(manifest)==12L, all(file.exists(manifest$path)), all(table(manifest$year)==3L))
  extra <- file.path(path,'copy')
  dir.create(extra)
  stopifnot(file.create(file.path(extra,names[1])))
  stopifnot(inherits(try(source_manifest(path),silent=TRUE),'try-error'))
})
