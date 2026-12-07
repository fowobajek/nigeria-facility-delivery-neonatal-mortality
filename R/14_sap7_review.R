# SAP7 diagnostics, secondary uncertainty, and sensitivity orchestration.
# Definitions only: sourcing this file does not execute an analysis.
sap7_review_archive <- function(files,reason) {
 files<-files[file.exists(files)];if(!length(files))return(invisible(NULL))
 root<-file.path(BASE,'output','superseded',PROFILE,'sap7');dir.create(root,recursive=TRUE,showWarnings=FALSE)
 dest<-tempfile(pattern='review_',tmpdir=root);if(!dir.create(dest))stop('Cannot create SAP7 review archive')
 for(f in files)if(!file.rename(f,file.path(dest,basename(f))))stop('Cannot archive ',f)
 writeLines(reason,file.path(dest,'reason.txt'));log_msg('sap7 archived ',length(files),' artifacts to ',dest)
}
sap7_review_signature <- function(d,cfg,options,legacy=FALSE) {
 files<-file.path(BASE,'R',c('14_sap7_review.R','11_sap7_inputs.R','14_sap7_secondary.R','sap07_causal.R','extensions/causal_imputation.R','extensions/causal_policy.R'))
 hashes<-unname(tools::md5sum(files))
 if(legacy){
  # Reconstruct the former signature only for the audited, compute-equivalent
  # revision and only for modules that never call the imputation functions.
  if(identical(options$module,'multiple_imputation')||!sap7_compatible_review_revision(hashes[1L]))return(NULL)
  hashes[c(1L,5L)]<-c('664c5fc1f8aef90fa48b8468d4d893c3','67f4f06023790fb565de963ba618596e')
 }else if(!identical(options$module,'multiple_imputation')){
  hashes<-hashes[-5L]
 }
 sap7_hash(list(version=1L,primary=sap7_checkpoint_signature(d,cfg),options=options,
  # Include sensitivity/subgroup membership and auxiliaries, not internal pointers.
  data=setNames(lapply(names(d),function(n)d[[n]]),names(d)),
  code=hashes,policy_packages=if(identical(options$module,'policy'))
    vapply(c('ranger','rpart'),function(p)as.character(utils::packageVersion(p)),character(1))else NULL,
  mice=if(requireNamespace('mice',quietly=TRUE))as.character(utils::packageVersion('mice'))else 'unavailable'))
}
sap7_bundle_empty <- function()data.table(replicate=integer(),target_id=character(),estimate=numeric(),error=character())
sap7_bundle_validate <- function(x,B,targets) {
 x<-copy(as.data.table(x))
 if(!all(c('replicate','target_id','estimate','error')%in%names(x)))stop('Incomplete SAP7 bundle schema')
 if(!is.numeric(x$replicate)||any(!is.finite(x$replicate))||any(x$replicate!=floor(x$replicate)|x$replicate<1|x$replicate>B))stop('Invalid SAP7 bundle replicate IDs')
 if(anyNA(x$target_id)||any(!x$target_id%in%targets)||anyDuplicated(x[,.(replicate,target_id)]))stop('Invalid/duplicate SAP7 bundle targets')
 if(!is.numeric(x$estimate)||any(is.infinite(x$estimate)))stop('Invalid SAP7 bundle estimates')
 x[,error:=as.character(error)]
 if(any(is.finite(x$estimate)&!is.na(x$error)&nzchar(x$error)))stop('Successful SAP7 estimate has an error')
 x<-x[,.(replicate=as.integer(replicate),target_id=as.character(target_id),estimate,error)]
 setorder(x,replicate,target_id);x
}
sap7_bundle_merge <- function(rows,answers,batch,B,targets) {
 # Workers and stored ledgers may arrive with different column orders.
 prior<-sap7_bundle_validate(rows,B,targets)
 incoming<-rbindlist(lapply(answers,sap7_bundle_validate,B=B,targets=targets),use.names=TRUE)
 if(any(!incoming$replicate%in%batch))stop('Unexpected SAP7 batch replicate IDs')
 sap7_bundle_validate(rbindlist(list(prior[!replicate%in%batch],incoming),use.names=TRUE),B,targets)
}
sap7_bundle_retry <- function(rows,B,targets) {
 good<-rows[is.finite(estimate),.(n=uniqueN(target_id)),by=replicate][n==length(targets),replicate]
 setdiff(seq_len(B),good)
}
sap7_review_refits <- function(d,cfg,module,targets,one,options=list(),B=B_CAUSAL) {
 stopifnot(length(B)==1L,is.finite(B),B>=1,B==floor(B),length(targets)>0L,!anyDuplicated(targets))
 path<-file.path(OUT,'sap7',paste0(module,'_refit_bundle.rds'))
 options<-c(options,list(targets=targets,B=B,module=module))
 signature<-sap7_review_signature(d,cfg,options)
 rows<-sap7_bundle_empty()
 if(file.exists(path)){
  old<-tryCatch(readRDS(path),error=function(e)NULL)
  compatible<-is.list(old)&&identical(old$signature,signature)
  if(!compatible&&is.list(old)&&is.character(old$signature)&&length(old$signature)==1L){
   legacy<-sap7_review_signature(d,cfg,options,legacy=TRUE)
   compatible<-!is.null(legacy)&&identical(old$signature,legacy)
  }
  if(compatible)rows<-tryCatch(sap7_bundle_validate(old$rows,B,targets),error=function(e)NULL)
  if(compatible&&!is.null(rows)&&!identical(old$signature,signature)){
   sap7_write_rds(list(signature=signature,rows=rows),path)
   log_msg('sap7 verified and retained ',module,' checkpoint')
  }
  if(!compatible||is.null(rows)){sap7_review_archive(path,'Incompatible or malformed review checkpoint');rows<-sap7_bundle_empty()}
 }
 todo<-sap7_bundle_retry(rows,B,targets)
 cores<-if(.Platform$OS.type=='windows')1L else CORES
 old_threads<-data.table::getDTthreads();on.exit(data.table::setDTthreads(old_threads),add=TRUE)
 worker<-function(b){
  data.table::setDTthreads(1L)
  tryCatch({
   a<-copy(d);a[,wt:=wt*sap7_multipliers(a,SEED+10000+b)];a<-a[wt>0]
   ans<-as.data.table(one(a,SEED+b));ans[,replicate:=b]
   if(!'error'%in%names(ans))ans[,error:=NA_character_]
   ans[!is.finite(estimate)&(is.na(error)|!nzchar(error)),error:='Non-finite target estimate']
   if(!setequal(ans$target_id,targets))stop('Worker omitted a requested target')
   sap7_bundle_validate(ans,B,targets)
  },error=function(e)data.table(replicate=b,target_id=targets,estimate=NA_real_,error=conditionMessage(e)))
 }
 failures<-character()
 for(batch in split(todo,ceiling(seq_along(todo)/cores))){
  ans<-if(cores==1L)lapply(batch,worker)else parallel::mclapply(batch,worker,mc.cores=cores,mc.set.seed=FALSE)
  ans<-lapply(seq_along(batch),function(j){
   if(is.data.frame(ans[[j]]))return(ans[[j]])
   data.table(replicate=batch[j],target_id=targets,estimate=NA_real_,error='Bootstrap worker terminated without returning a result')
  })
  rows<-sap7_bundle_merge(rows,ans,batch,B,targets)
  sap7_write_rds(list(signature=signature,rows=rows),path)
  log_msg('sap7 ',module,' refit ',max(batch),'/',B)
  if(module=='multiple_imputation'){
   current<-rows[replicate%in%batch]
   failures<-if(all(!is.finite(current$estimate)))c(failures,current$error)else character()
   if(length(failures)>=3L&&uniqueN(tail(failures,3L))==1L){
    write_csv(rows,file.path(OUT,'sap7',paste0(module,'_refit_diagnostics.csv')))
    stop('Three successive imputation draws failed with the same error. Checkpoint saved: ',tail(failures,1L))
   }
  }
 }
 # Persist diagnostics even when some targets are not estimable.
 write_csv(rows,file.path(OUT,'sap7',paste0(module,'_refit_diagnostics.csv')))
 rows
}
sap7_target_catalog <- function(d) {
 a<-data.table(target_id=c('primary',paste0('pooled_',c(1.5,3)),paste0('year2024_',c(1.5,2,3))),
  group=c(rep('all',3),rep('year',3)),level=c(rep('all',3),rep('2024',3)),delta=c(2,1.5,3,1.5,2,3),primary=c(TRUE,rep(FALSE,5)))
 for(v in c('v025','v190','v106','zone'))for(g in sort(unique(na.omit(as.character(d[[v]])))))
  a<-rbind(a,data.table(target_id=paste(v,g,sep=':'),group=v,level=g,delta=2,primary=FALSE))
 a[,years:=vapply(seq_len(.N),function(j)paste(sort(unique(d$year[sap7_target_rows(d,a[j])])),collapse=','),character(1))]
 a
}
sap7_target_rows <- function(d,target) {
 if(target$group=='all')rep(TRUE,nrow(d))else !is.na(d[[target$group]])&as.character(d[[target$group]])==target$level
}
sap7_target_estimates <- function(d,p,catalog,bootstrap=FALSE) {
 rbindlist(lapply(seq_len(nrow(catalog)),function(j){
  target<-catalog[j];ix<-which(sap7_target_rows(d,target));q<-d[ix]
  # Apply reporting thresholds to point cohorts, not repeatedly to resamples:
  # dropping low-event resamples would condition/truncate the bootstrap distribution.
  support<-bootstrap||(sum(q$y)>=20&&sum(1-q$y)>=20&&uniqueN(q$psu)>=10)
  ok<-nrow(q)>0&&support&&
      identical(paste(sort(unique(q$year)),collapse=','),target$years)
  result<-if(ok)incremental(q,p[ix],target$delta)else data.table(risk_difference_per_1000=NA_real_)
  cbind(target,result,data.table(n=nrow(q),events=sum(q$y),PSUs=uniqueN(q$psu),
   facility_events=sum(q$y[q$facility==1]),nonfacility_events=sum(q$y[q$facility==0]),
   estimate=result$risk_difference_per_1000,error=if(ok)NA_character_ else 'Insufficient events/non-events/PSUs or missing target year'))
 }),fill=TRUE)
}
sap7_interval_table <- function(point,rows,B=B_CAUSAL,simultaneous=FALSE) {
 out<-copy(point)
 ci<-rbindlist(lapply(out$target_id,function(id){
  v<-rows[target_id==id&is.finite(estimate),estimate]
  point_ok<-is.finite(out$estimate[match(id,out$target_id)]);ok<-point_ok&&length(v)>=ceiling(.95*B)
  data.table(target_id=id,lower=if(ok)quantile(v,.025)else NA_real_,upper=if(ok)quantile(v,.975)else NA_real_,
   bootstrap_se=if(ok)sd(v)else NA_real_,successful=length(v),failed=B-length(v),requested=B,
   interval_status=if(!point_ok)'point_not_estimable'else if(ok)'pointwise'else'insufficient_refits')
 }))
 out<-merge(out,ci,by='target_id',all.x=TRUE,sort=FALSE)
 out[,`:=`(simultaneous_lower=NA_real_,simultaneous_upper=NA_real_,simultaneous_status='not_requested')]
 if(simultaneous){
  ids<-out[primary==FALSE&is.finite(estimate),target_id]
  out[target_id%in%ids,simultaneous_status:='insufficient_joint_refits']
  if(length(ids)){
   wide<-dcast(rows[target_id%in%ids],replicate~target_id,value.var='estimate')
   if(all(ids%in%names(wide))){
    mat<-as.matrix(wide[,..ids]);good<-rowSums(is.finite(mat))==length(ids);pt<-out$estimate[match(ids,out$target_id)]
    se<-out$bootstrap_se[match(ids,out$target_id)]
    if(sum(good)>=ceiling(.95*B)&&all(is.finite(se))){
     centered<-sweep(mat[good,,drop=FALSE],2,pt,'-')
     varying<-se>0
     # An empirically constant target contributes zero to the maximum only
     # when its draws also agree with its point estimate.
     if(any(!varying)&&any(abs(centered[,!varying,drop=FALSE])>1e-12))return(out)
     critical<-0
     if(any(varying)){
      errors<-sweep(centered[,varying,drop=FALSE],2,se[varying],'/')
      critical<-as.numeric(quantile(apply(abs(errors),1,max),.95))
     }
     bounds<-data.table(target_id=ids,lo=pt-critical*se,hi=pt+critical*se)
     out[bounds,on='target_id',`:=`(simultaneous_lower=i.lo,simultaneous_upper=i.hi,simultaneous_status='max_standardised_bootstrap')]
    }
   }
  }
 }
 out
}
sap7_diagnostic_metrics <- function(y,p,w) {
 z<-metrics(y,p,w);lp<-qlogis(clamp(p))
 m<-tryCatch(suppressWarnings(glm(y~1+offset(lp),weights=w/mean(w),family=quasibinomial())),error=function(e)NULL)
 z[,`:=`(mean_prediction=wm(p,w),calibration_in_the_large=if(is.null(m))NA_real_ else unname(coef(m)[1]))];z
}
sap7_diagnostic_data <- function(d,p) {
 w<-weights_round(d);observed<-ifelse(d$facility==1,p$m1,p$m0)
 cells<-list(overall=seq_len(nrow(d)))
 for(y in sort(unique(d$year)))cells[[paste0('year_',y)]]<-which(d$year==y)
 for(a in 0:1)cells[[paste0('exposure_',a)]]<-which(d$facility==a)
 rows<-list();cal<-list();j<-0L
 for(cell_name in names(cells))for(model_name in c('propensity','observed_outcome')){
  if(model_name=='propensity'&&startsWith(cell_name,'exposure_'))next
  ix<-cells[[cell_name]];y<-if(model_name=='propensity')d$facility[ix]else d$y[ix]
  pred<-if(model_name=='propensity')p$e[ix]else observed[ix]
  j<-j+1L;rows[[j]]<-cbind(cell=cell_name,model=model_name,sap7_diagnostic_metrics(y,pred,w[ix]))
  bins<-unique(quantile(pred,seq(0,1,.1)));q<-data.table(y=y,p=pred,w=w[ix],psu=d$psu[ix])
  q[,bin:=if(length(bins)>1)cut(p,bins,include.lowest=TRUE)else factor(1)]
  tab<-q[,.(n=.N,events=sum(y),PSUs=uniqueN(psu),observed=wm(y,w),predicted=wm(p,w)),by=bin]
  set(tab,j='cell',value=rep(cell_name,nrow(tab)))
  set(tab,j='model',value=rep(model_name,nrow(tab)));cal[[j]]<-tab
 }
 list(metrics=rbindlist(rows,use.names=TRUE),calibration=rbindlist(cal,use.names=TRUE))
}
sap7_report_diagnostics <- function(d,p) {
 diagnostics<-sap7_diagnostic_data(d,p);w<-weights_round(d)
 publication_table(diagnostics$metrics,'sap7','Table_nuisance_diagnostics','Out-of-fold nuisance-model diagnostics',
  'Outcome diagnostics use predictions at the observed delivery setting, not the unobserved counterfactual. The calibration intercept from a joint slope fit differs from calibration-in-the-large (slope fixed at one). Survey-weighted diagnostics do not establish causal identification.')
 cal<-diagnostics$calibration;write_csv(cal,file.path(OUT,'sap7','nuisance_calibration_bins.csv'))
 for(model_name in c('propensity','observed_outcome')){
  subset<-cal[model==model_name]
  line_cells<-subset[,.(bins=.N),by=cell][bins>=2L,cell]
  save_plot(ggplot(subset,aes(predicted,observed))+geom_abline(slope=1,intercept=0,lty=2,color='grey50')+
   geom_line(data=subset[cell%in%line_cells],aes(group=cell))+geom_point()+facet_wrap(~cell)+coord_equal()+
   labs(x='Predicted probability',y='Survey-weighted observed proportion',title=paste('Out-of-fold',model_name,'calibration')),
   'sap7',paste0('Figure_',model_name,'_calibration'),10,7)
 }
 folds_table<-d[,.(n=.N,events=sum(y),facility_events=sum(y[facility==1]),nonfacility_events=sum(y[facility==0]),PSUs=uniqueN(psu)),by=.(fold=p$fold,year)]
 write_csv(folds_table,file.path(OUT,'sap7','crossfit_support.csv'))
 support<-data.table(exposure=d$facility,e=p$e,w=w)[,.(n=.N,survey_weight_effective_n=neff(w),
  weighted_below_005=wm(as.numeric(e<.05),w),weighted_above_095=wm(as.numeric(e>.95),w)),by=exposure]
 publication_table(support,'sap7','Table_support_tails','Propensity tails by delivery setting',
  'Effective n uses survey weights only; it is not a propensity-weight effective sample size. Tail shares are descriptive. Primary incremental standardisation is not trimmed at these thresholds.')
}
sap7_sensitivity_specs <- function()list(
 no_height=list(vars=setdiff(CAUSAL_X,'v438'),target='same analytic population',kind='all'),
 conservative_followup=list(vars=CAUSAL_X,target='Exact 28 days where available and at least two calendar-month boundaries otherwise',kind='conservative'),
 stable_residence=list(vars=CAUSAL_X,target='Births to mothers documented to reside locally before birth in rounds measuring residence duration',kind='resident'),
 complete_case=list(vars=CAUSAL_X,target='complete observed core covariates; first-birth interval structural',kind='complete'),
 preexisting_proxies=list(vars=unique(c(TIMEVALID,'m10')),target='same population; mutable interview-time context excluded',kind='all'),
 recall_12_months=list(vars=CAUSAL_X,target='most recent births within 12 months',kind='recent'),
 extended_ANC=list(vars=unique(c(CAUSAL_X,'m13','m1','anc_doctor','anc_nurse_midwife','anc_aux_midwife')),target='same population; ANC timing/provider and tetanus added',kind='all'),
 extended_ANC_count=list(vars=unique(c(CAUSAL_X,'m13','m1','anc_doctor','anc_nurse_midwife','anc_aux_midwife','m14')),target='same population; ANC visit count also added',kind='all'))
sap7_geography_data <- function(d,p) {
 q<-copy(d);q[,`:=`(propensity=p$e,natural_risk=p$e*p$m1+(1-p$e)*p$m0)]
 a<-q[,.(n=.N,PSUs=uniqueN(psu),mean_propensity=wm(propensity,wt),mean_natural_risk=wm(natural_risk,wt)),by=.(year,state)]
 a[,reportable:=n>=100&PSUs>=10]
 a[reportable==FALSE,`:=`(mean_propensity=NA_real_,mean_natural_risk=NA_real_)]
 a
}
sap7_report_geography <- function(d,p) {
 a<-sap7_geography_data(d,p)
 publication_table(a,'sap7','Table_state_descriptive_predictions','Descriptive state-level model predictions',
  'Survey-weighted means of out-of-fold predictions within each survey/state; not state intervention effects. Cells with fewer than 100 births or 10 PSUs are suppressed. These maps have no state-effect uncertainty and cannot guide allocation.')
 for(yr in sort(unique(a$year))){
  if(is.null(BOUNDARIES[[as.character(yr)]]))stop('Missing survey-matched boundary for ',yr)
  for(field in c('mean_propensity','mean_natural_risk')){
   map<-BOUNDARIES[[as.character(yr)]]
   map<-map[map$REGVAR=='shstate',]
   values<-a[year==yr]
   idx<-match(map$state,values$state)
   if(nrow(map)!=37L||anyNA(idx))stop('Incomplete state crosswalk in ',yr)
   is_risk<-field=='mean_natural_risk'
   unit<-if(is_risk)1000 else 100
   map$value<-values[[field]][idx]*unit
   bounds<-range(a[[field]]*unit,finite=TRUE)
   label<-if(is_risk)'Neonatal deaths per 1,000'else'Facility delivery (%)'
   name<-if(is_risk)'natural_risk'else'propensity'
   save_plot(ggplot(map)+geom_sf(aes(fill=value),color='white',linewidth=.15)+
    scale_fill_viridis_c(name=label,limits=bounds,na.value='grey85')+theme_void()+
    labs(title=paste(label,yr),caption='Survey-weighted descriptive predictions. Grey indicates insufficient support.'),
    'sap7',paste0('Figure_state_',name,'_',yr),7,6)
  }
 }
 source(file.path(BASE,'R','06_diagrams.R'))
 nodes<-data.table(id=c('X','P','U','A','M','Y','S'),
  label=c('Pre-existing socioeconomic and reproductive risk','Interview-time proxies','Unmeasured complications and referral urgency',
          'Actual delivery setting','Received care / delivery processes','Neonatal outcome','Condition on observed live birth'),
  type=c('unmeasured','observed','unmeasured','observed','mediator','observed','selected'))
 edges<-data.table(from=c('X','X','X','U','U','U','A','A','A','M'),to=c('P','A','Y','A','Y','S','M','Y','S','Y'))
 plot_dag(nodes,edges,'SAP7: conceptual causal and selection structure',
  'Arrows are assumptions, not findings. Interview-time proxies do not fully measure baseline risk. Actual setting is not randomised access.',
  'sap7','Figure_DAG')
}
sap7_sensitivity_data <- function(d,spec,bootstrap=FALSE) {
 q<-copy(d);sap7_require_columns(q,spec$vars,'Sensitivity inputs',TRUE)
 if(spec$kind=='complete'){
  q[first_birth%in%TRUE&is.na(b11),b11:=0]
  keep<-Reduce('&',lapply(spec$vars,function(v){x<-q[[v]];if(is.numeric(x))is.finite(x)else !is.na(x)}))
  q<-q[keep]
 }
 if(spec$kind=='recent')q<-q[age_month<12]
 if(spec$kind=='conservative')q<-q[ifelse(is.finite(exact_days),exact_days>=28,age_month>=2)]
 if(spec$kind=='resident')q<-q[resident_before_birth==TRUE]
 expected_years<-if(spec$kind=='resident')unique(d$year[d$resident_before_birth %in% TRUE])else unique(d$year)
 if(!length(expected_years)||!setequal(unique(q$year),expected_years))stop('Sensitivity is missing an entire survey round')
 gate<-q[,.(events=sum(y),nonevents=sum(1-y),PSUs=uniqueN(psu)),by=facility]
 minimum<-if(bootstrap)1L else 100L;minimum_psu<-if(bootstrap)1L else 10L
 if(nrow(gate)!=2||any(gate$events<minimum|gate$nonevents<minimum|gate$PSUs<minimum_psu))stop('Sensitivity lacks exposure-arm event support')
 q
}
sap7_run_sensitivities <- function(d,cfg,status) {
 specs<-sap7_sensitivity_specs();result<-list()
 for(name in names(specs)){
  spec<-specs[[name]];status(paste0('sensitivity_',name),'running',spec$target)
  ans<-tryCatch({
   q<-sap7_sensitivity_data(d,spec);pp<-causal_crossfit(q,vars=spec$vars,cfg=cfg)
   point<-data.table(target_id=name,estimate=incremental(q,pp,2)$risk_difference_per_1000,n=nrow(q),events=sum(q$y),years=paste(sort(unique(q$year)),collapse=','),target=spec$target)
   one<-function(a,seed){a<-sap7_sensitivity_data(a,spec,bootstrap=TRUE);pr<-causal_crossfit(a,vars=spec$vars,cfg=cfg,seed=seed)
    data.table(target_id=name,estimate=incremental(a,pr,2)$risk_difference_per_1000)}
   rows<-sap7_review_refits(d,cfg,paste0('sensitivity_',name),name,one,options=spec)
   table<-sap7_interval_table(point,rows)
   status(paste0('sensitivity_',name),if(table$successful>=ceiling(.95*B_CAUSAL))'executed'else'incomplete',spec$target)
   table
  },error=function(e){status(paste0('sensitivity_',name),'failed',conditionMessage(e));data.table(target_id=name,estimate=NA_real_,target=spec$target,interval_status='failed',error=conditionMessage(e))})
  result[[name]]<-ans
  publication_table(rbindlist(result,fill=TRUE),'sap7','Table_adjustment_sensitivities','Secondary adjustment and missing-data sensitivities',
   'Each interval refits preprocessing, propensity and outcome models in a rescaled PSU bootstrap. These are pointwise sensitivity intervals, not confirmatory tests. Complete-case and recall restrictions change the target population. ANC variables can introduce additional timing/measurement assumptions. No result is a causal effect without identification assumptions.')
 }
 invisible(result)
}
sap7_module_tracker <- function() {
 tab<-data.table(module=c('primary_and_secondary_refits','nuisance_diagnostics',paste0('sensitivity_',names(sap7_sensitivity_specs())),
  'short_followup_survival','fixed_policy_and_overlap','multiple_imputation','policy_learning','misclassification_and_livebirth_selection','geographic_maps','table_notes'),
  status='pending',detail='')
 # Derive count rather than relying on a fixed number of sensitivity modules.

 flush<-function()write_csv(tab,file.path(OUT,'sap7','implementation_scope.csv'));flush()
 function(module=NULL,status=NULL,detail=''){
  if(is.null(module))return(copy(tab))
  i<-match(module,tab$module);if(is.na(i))stop('Unknown SAP7 module: ',module)
  set(tab,i=i,j='status',value=status);set(tab,i=i,j='detail',value=detail);flush();invisible(NULL)
 }
}
