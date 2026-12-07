# Fold-frozen policy values and support-restricted targets share the primary nuisance fits.
sap7_fixed_targets <- function(d,p) {
  e <- p$e
  q <- 2*e/(1+e)
  score <- p$m1-p$m0 + d$facility/e*(d$y-p$m1) -
    (1-d$facility)/(1-e)*(d$y-p$m0)
  tilt <- list(frozen_odds2=rep(1,nrow(d)),supported_facility=as.numeric(e>=.05 & e<=.95),
               overlap_facility=e*(1-e))
  rbindlist(lapply(names(tilt),function(id) {
    weight <- d$wt*tilt[[id]]
    totals <- ave(weight,d$year,FUN=sum)
    ok <- all(totals>0)
    use <- weight>0
    contribution <- if(id=='frozen_odds2') (q-e)*score else score
    data.table(target_id=id,primary=FALSE,n=sum(use),events=sum(d$y[use]),
               estimate=if(ok) 1000*wm(contribution,weight/totals) else NA_real_)
  }))
}

# IPCW estimation of the day-28 binary outcome includes incomplete follow-up.
# Within each training round, birth-to-interview time is observed even for deaths.
sap7_censor_weights <- function(train) {
  event <- train$y==1
  known <- event | train$exact_days>=28
  stopifnot(all(is.finite(train$exact_days)),all(train$day_death[event]<=train$exact_days[event]))
  time <- ifelse(event,train$day_death,28)
  g <- numeric(nrow(train))
  for(yr in unique(train$year)) {
    ix <- which(train$year==yr)
    surv <- vapply(0:28,function(t) wm(as.numeric(train$exact_days[ix]>=t),train$wt[ix]),numeric(1))
    g[ix] <- surv[time[ix]+1L]
  }
  if(any(!is.finite(g[known]) | g[known]<=0))stop('Insufficient censoring support at the observed endpoint')
  ifelse(known,1/g,0)
}
sap7_short_followup <- function(d,cfg,seed) {
  fold <- folds(d,5,seed)
  p <- data.table(e=rep(NA_real_,nrow(d)),m0=NA_real_,m1=NA_real_)
  for(k in sort(unique(fold))) {
    tr <- copy(d[fold!=k]); test <- copy(d[fold==k])
    exposure <- copy(tr); exposure[,y:=facility]
    propensity <- fit_ensemble(exposure,CAUSAL_X,cfg,seed+k)
    tr[,wt:=wt*sap7_censor_weights(tr)]
    outcome <- fit_ensemble(tr[wt>0],c(CAUSAL_X,'facility'),cfg,seed+k)
    p[fold==k,e:=pred_ensemble(propensity,test)]
    test[,facility:=0]; p[fold==k,m0:=pred_ensemble(outcome,test)]
    test[,facility:=1]; p[fold==k,m1:=pred_ensemble(outcome,test)]
  }
  if(any(!is.finite(as.matrix(p))))stop('Incomplete day-28 predictions')
  data.table(target_id='day28_ipcw',estimate=incremental(d,p,2)$risk_difference_per_1000)
}
sap7_survival_sensitivity <- function(eligible,cfg) {
  dated <- eligible[is.finite(exact_days)]
  dated[,consistent:=y==0L | (is.finite(day_death) & day_death<=exact_days)]
  counts <- dated[,.(births=.N,insufficient_elapsed_time=sum(!consistent),
    recent_events=sum(consistent & exact_days<28 & y==1L),
    censored_alive=sum(consistent & exact_days<28 & y==0L)),by=year]
  write_csv(counts,file.path(OUT,'sap7','survival_followup_counts.csv'))
  d <- dated[consistent==TRUE]
  point <- sap7_short_followup(d,cfg,SEED)
  point[, `:=`(births=nrow(d),events=sum(d$y))]
  one <- function(a,seed)sap7_short_followup(a,cfg,seed)
  b <- sap7_review_refits(d,cfg,'day28_ipcw',point$target_id,one)
  tab <- sap7_interval_table(point,b)
  publication_table(tab,'sap7','Table_short_followup_survival','Neonatal risk through 28 days with right censoring',
    '2018 and 2024 with day-level dates, including births shortly before interview. All eligible births contribute to facility modelling and standardisation. Known outcomes are weighted by the inverse probability of follow-up to death or day 28, estimated within each training round. This assumes independent administrative censoring within round. Death dates incompatible with interview dates are excluded and counted. Earlier rounds enter the separate conservative date-boundary sensitivity.')
  if(any(tab$interval_status!='pointwise'))stop('Incomplete day-28 refit interval')
}

# Invert an exposure misclassification matrix within X for the treated proportions
# of all births and of neonatal deaths, then invert the outcome error model.
sap7_bias_tables <- function(d,p) {
  w <- weights_round(d)
  grid <- data.table(scenario=c('Recorded classification','Exposure errors','Outcome errors','Both errors'),
    setting_sensitivity=c(1,.98,1,.98),setting_specificity=c(1,.99,1,.99),
    death_sensitivity=c(1,1,.95,.95),death_specificity=c(1,1,.999,.999))
  joint_death <- p$e*p$m1+(1-p$e)*p$m0
  result <- rbindlist(lapply(seq_len(nrow(grid)),function(i){
    s <- grid[i]; je <- s$setting_sensitivity+s$setting_specificity-1
    true_e <- (p$e+s$setting_specificity-1)/je
    joint1 <- (p$e*p$m1-(1-s$setting_specificity)*joint_death)/je
    jy <- s$death_sensitivity+s$death_specificity-1
    m1 <- (joint1/true_e+s$death_specificity-1)/jy
    m0 <- ((joint_death-joint1)/(1-true_e)+s$death_specificity-1)/jy
    feasible <- is.finite(true_e)&true_e>0&true_e<1&is.finite(m1)&m1>=0&m1<=1&is.finite(m0)&m0>=0&m0<=1
    cbind(s,data.table(incompatible_weight_percent=100*sum(w[!feasible]),
      risk_difference_per_1000=if(all(feasible))1000*wm((2*true_e/(1+true_e)-true_e)*(m1-m0),w)else NA_real_))
  }))
  publication_table(result,'sap7','Table_misclassification_scenarios','Sensitivity to recorded delivery setting and neonatal death',
    'Illustrative, fixed nondifferential sensitivities and specificities conditional on predictors and independent classification errors. A scenario incompatible with any conditional probabilities has no full-population estimate. Sampling uncertainty and error-rate uncertainty are separate.')
  grid <- CJ(fetal_loss_facility_path=c(0,.02,.04),fetal_loss_nonfacility_path=c(0,.02,.04))
  shift <- 2*p$e/(1+p$e)-p$e
  grid[,composite_difference_per_1000:=vapply(seq_len(.N),function(i){
    f1<-fetal_loss_facility_path[i];f0<-fetal_loss_nonfacility_path[i]
    1000*wm(shift*((f1+(1-f1)*p$m1)-(f0+(1-f0)*p$m0)),w)
  },numeric(1))]
  publication_table(grid,'sap7','Table_livebirth_selection_scenarios','Illustrative fetal-loss and neonatal-death composite',
    'Hypothetical pregnancies with an assigned delivery pathway and the observed live-birth covariate mix and pathway probabilities. Scenario fetal-loss probabilities precede neonatal risk among live births. Delivery pathway for fetal losses and these probabilities are unobserved. Units are composite events per 1,000 hypothetical pregnancies. This does not identify selection from maternal survival or nonresponse.')
}

sap7_forest <- function(intervals) {
  a <- copy(intervals[primary==FALSE & is.finite(lower)])
  groups <- c(all='Pooled surveys',year='2024 survey',v025='Residence',v190='Wealth',v106='Education',zone='Zone')
  a[,panel:=factor(unname(groups[group]),levels=unname(groups))]
  a[,label:=ifelse(group %in% c('all','year'),paste('Odds multiplier',delta),tools::toTitleCase(level))]
  save_plot(ggplot(a,aes(estimate,label))+geom_vline(xintercept=0,lty=2,color='grey50')+
    geom_segment(aes(x=lower,xend=upper,yend=label),linewidth=.7)+
    geom_segment(data=a[is.finite(simultaneous_lower)],aes(x=simultaneous_lower,xend=simultaneous_upper,yend=label),linetype=3)+
    geom_point()+facet_grid(panel~.,scales='free_y',space='free_y')+
    labs(x='Adjusted risk difference per 1,000 live births',y=NULL,
         caption='Solid lines show pointwise 95% intervals. Dotted lines show simultaneous intervals across the secondary family.'),
    'sap7','Figure_secondary_intervals',9,10)
}
sap7_table_notes <- function() {
  paths <- list.files(file.path(OUT,'sap7'),pattern='^Table_.*[.]html$',full.names=TRUE)
  for(path in paths){
    tex <- sub('[.]html$','.tex',path)
    if(!file.exists(tex)) next
    note <- xml2::xml_text(xml2::xml_find_first(xml2::read_html(path),".//p[@class='note']"))
    lines <- readLines(tex,warn=FALSE)
    if(is.na(note)||!nzchar(note)||any(grepl('% SAP7 note',lines,fixed=TRUE))) next
    at <- match('\\end{tabular}',lines)
    if(is.na(at))stop('Could not locate the end of the LaTeX table in ',tex)
    # kable's public escaping path also handles LaTeX metacharacters in notes.
    escaped <- as.character(knitr::kable(matrix(note,nrow=1),format='latex',col.names=NULL,escape=TRUE))
    text_lines <- strsplit(escaped,'\n',fixed=TRUE)[[1L]]
    row <- text_lines[endsWith(text_lines,'\\\\')]
    if(length(row)!=1L)stop('Unexpected LaTeX note formatting')
    note_line <- substr(row,1,nchar(row)-2L)
    writeLines(append(lines,c('% SAP7 note',paste0('\\par\\smallskip{\\footnotesize ',note_line,'\\par}')),after=at),tex)
  }
}
