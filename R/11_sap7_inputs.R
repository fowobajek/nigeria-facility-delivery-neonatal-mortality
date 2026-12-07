# SAP7 input definitions. DHS 2008 final report, Appendix B.6, stratifies within state.
sap7_design_frame <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    frame <- rbindlist(lapply(c(2008,2013,2018,2024), function(yr) {
      ir <- raw(yr, 'IR')
      cluster <- getn(ir,'v021')
      cluster[is.na(cluster)] <- getn(ir,'v001')[is.na(cluster)]
      state <- getn(ir,'sstate')
      residence <- getn(ir,'v025')
      if (anyNA(cluster) || anyNA(state) || !all(residence %in% 1:2)) stop('Incomplete survey design in ',yr)
      unique(data.table(year=yr, psu=key(yr,cluster), strata=key(yr,state,residence)))
    }))
    assert_unique(frame,'psu','SAP7 full respondent design')
    if (uniqueN(frame[year==2008,strata]) != 74L) stop('Expected 74 sampling strata in 2008')
    cached <<- frame
    frame
  }
})
sap7_multipliers <- function(d,seed,frame=sap7_design_frame()) {
  u <- copy(frame[year %in% unique(d$year)])
  idx <- match(d$psu,u$psu)
  if (anyNA(idx) || !all(d$strata==u$strata[idx])) stop('Cohort and resampling frame disagree')
  set.seed(seed)
  u[, multiplier := {
    n <- .N
    if(n==1L) 1 else n/(n-1)*tabulate(sample.int(n,n-1L,replace=TRUE),nbins=n)
  }, by=strata]
  u$multiplier[idx]
}

# Common named categories in both coarsely coded and detailed DHS rounds.
# Source categories with no shared counterpart remain observed in the residual group.
sap7_ethnicity <- function(x) {
  label <- gsub('[[:space:]]+','',tolower(trimws(as.character(x))))
  aliases <- c('igbo/ibo'='igbo','ibo'='igbo','ijaw/izon'='ijaw/izon','kanuri/beriberi'='kanuri/beriberi')
  i <- match(label,names(aliases))
  label[!is.na(i)] <- unname(aliases[i[!is.na(i)]])
  common <- c('hausa','fulani','yoruba','igbo','ijaw/izon','kanuri/beriberi','tiv','ibibio','igala','ekoi')
  label[!is.na(label) & !label %in% common] <- 'other reported ethnicity'
  label
}

sap7_prepare_inputs <- function(report=FALSE) {
  years <- c(2008,2013,2018,2024)
  frame <- sap7_design_frame()
  births <- read_cache('births')[year %in% years & between(age_month,0,23)]
  births[, y := neonatal]
  flow <- list()
  record <- function(stage,d) {
    flow[[length(flow)+1L]] <<- data.table(stage=stage,n=nrow(d),psus=uniqueN(d$psu),
                                          events=sum(d$y==1,na.rm=TRUE),unknown_outcome=sum(is.na(d$y)))
  }
  record('Reported live births in the preceding 24 months',births)
  d <- births[recent==TRUE & is.finite(wt) & wt>0]
  rm(births)
  record('Most recent delivery with positive survey weight',d)
  providers <- list()
  rounds <- lapply(years,function(yr) {
    z <- copy(d[year==yr])
    k <- raw(yr,'KR')
    aux <- if(yr==2024) 'm2h' else 'm2c'
    fields <- c('m2a','m2b',aux)
    labels <- vapply(fields,function(v) as.character(attr(k[[v]],'label')),character(1))
    if(!all(mapply(grepl,c('doctor','nurse','auxiliary midwife'),labels,MoreArgs=list(ignore.case=TRUE))))
      stop('Unrecognised antenatal provider labels in ',yr)
    providers[[as.character(yr)]] <<- data.table(year=yr,variable=fields,source_label=unname(labels),
      harmonised=c('anc_doctor','anc_nurse_midwife','anc_aux_midwife'))
    kid <- key(yr,k$caseid,getn(k,'bidx'))
    if(anyDuplicated(kid)) stop('Repeated KR identifier')
    idx <- match(z$id,kid)
    z <- z[!is.na(idx)]; idx <- idx[!is.na(idx)]
    z[, facility := facility_code(getn(k,'m15')[idx],yr)]
    care <- features(k[idx],c('m10','m13','m1','m14'))
    for(v in names(care)) set(z,j=v,value=care[[v]])
    for(j in seq_along(fields)) {
      x <- getn(k,fields[j])[idx]
      set(z,j=providers[[as.character(yr)]]$harmonised[j],value=ifelse(x %in% 0:1,x,NA_real_))
    }
    br <- raw(yr,'BR')
    idx <- match(z$id,key(yr,br$caseid,getn(br,'bidx')))
    if(anyNA(idx)) stop('Missing BR timing or plurality record in ',yr)
    order_in_set <- getn(br,'b0')[idx]
    z[, first_birth := bord==1 | (order_in_set>1 & bord==order_in_set)]
    z[first_birth==TRUE,b11:=0]
    z[, exact_days := getn(br,'v008a')[idx]-getn(br,'b18')[idx]]
    z[, age_days := fifelse(is.finite(exact_days),exact_days,age_month*30.4375)]
    ir <- raw(yr,'IR')
    idx <- match(z$mother,key(yr,ir$caseid))
    if(anyNA(idx)) stop('Unmatched mothers in SAP7')
    tenure <- getn(ir,'v104')[idx]
    if(grepl('^NA[ -]',attr(ir$v104,'label') %||% '',ignore.case=TRUE)) tenure[] <- NA_real_
    # Whole completed years give a conservative lower bound on residence duration.
    z[, resident_before_birth := tenure==95 | (tenure %in% 0:94 & 12*tenure>=age_month+1)]
    z[!is.finite(tenure) | tenure %in% 97:99,resident_before_birth:=NA]
    z
  })
  d <- rbindlist(rounds,use.names=TRUE)
  idx <- match(d$psu,frame$psu)
  if(anyNA(idx)) stop('Missing SAP7 sampling clusters')
  d[, strata:=frame$strata[idx]]
  record('Linked to child delivery module',d)
  complete <- d[age_days>=28]
  record('At least 28 days from birth to interview, recorded or approximated',complete)
  complete <- complete[facility %in% 0:1]
  record('Classifiable delivery setting',complete)
  complete <- complete[y %in% 0:1]
  record('Classifiable neonatal outcome',complete)
  walk <- unique(d[,.(year,source=v131,harmonised=sap7_ethnicity(v131))])
  d[,v131:=sap7_ethnicity(v131)]
  complete[,v131:=sap7_ethnicity(v131)]
  eligible <- d[facility %in% 0:1 & y %in% 0:1 & age_days>=0]
  assert_unique(eligible,'id','SAP7 linked births')
  if(report){
    dest <- file.path(OUT,'sap7')
    write_csv(rbindlist(flow),file.path(dest,'cohort_flow.csv'))
    write_csv(rbindlist(providers),file.path(dest,'antenatal_provider_crosswalk.csv'))
    write_csv(walk,file.path(dest,'ethnicity_crosswalk.csv'))
    by_stratum <- frame[,.(responding_PSUs=.N),by=.(year,strata)]
    write_csv(by_stratum[,.(strata=.N,responding_PSUs=sum(responding_PSUs),
      singleton_strata=sum(responding_PSUs==1L)),by=year],file.path(dest,'survey_design.csv'))
    timing <- eligible[,.(births=.N,day_dated=sum(is.finite(exact_days)),
      month_approximated=sum(!is.finite(exact_days)),primary_eligible=sum(age_days>=28),
      conservative_eligible=sum(ifelse(is.finite(exact_days),exact_days>=28,age_month>=2)),
      month_rule_discordant=if(any(is.finite(exact_days)))sum((exact_days>=28)!=(age_month*30.4375>=28),na.rm=TRUE)else NA_integer_),by=year]
    write_csv(timing,file.path(dest,'followup_timing.csv'))
  }
  list(primary=complete,eligible=eligible)
}
