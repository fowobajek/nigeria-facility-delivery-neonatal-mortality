# Exclude structural zero intervals from the donor pool for parous deliveries.
mice.impute.sap7_interval <- function(y,ry,x,wy=NULL,...) {
 mice::mice.impute.pmm(y,ry & is.finite(y) & y>0,x,wy=wy,...)
}
# Training-fold chained-equation imputation sensitivity. Definitions only.
# mice's univariate pmm/logreg/polyreg methods honour ignore=train/test masking.
# Reference: https://amices.org/mice/reference/mice
sap7_mi_input <- function(d,vars,train,test) {
 q<-as.data.frame(d[,c(vars,'facility','y'),with=FALSE])
 # Structural first-birth intervals are represented by zero AND their explicit flag.
 q$b11[d$first_birth%in%TRUE&is.na(q$b11)]<-0
 if('v131' %in% names(q)) q$v131<-sap7_ethnicity(q$v131)
 q$survey_year<-factor(d$year);q$log_sampling_weight<-log(d$wt)
 q$facility<-factor(q$facility,levels=0:1);q$y<-factor(q$y,levels=0:1)
 q$facility[test]<-NA;q$y[test]<-NA
 for(v in names(q))if(is.character(q[[v]])||is.factor(q[[v]])||is.logical(q[[v]])){
  lev<-sort(unique(as.character(q[[v]][train][!is.na(q[[v]][train])])))
  q[[v]]<-factor(as.character(q[[v]]),levels=lev)
 }
 absent<-names(q)[vapply(q,function(x)all(is.na(x[train])),logical(1))]
 if(any(c('facility','y')%in%absent))stop('Missing training exposure/outcome in imputation fold')
 q<-q[,setdiff(names(q),absent),drop=FALSE]
 initial<-q;method<-setNames(rep('',ncol(q)),names(q))
 for(v in names(q)){
  observed<-q[[v]][train][!is.na(q[[v]][train])]
  if(is.factor(q[[v]])){
   fill<-names(which.max(table(observed)));initial[[v]][is.na(initial[[v]])]<-fill
   if(anyNA(q[[v]])&&length(unique(observed))>1)method[v]<-if(nlevels(q[[v]])==2)'logreg'else'polyreg'
  }else{
   initial[[v]][is.na(initial[[v]])]<-median(observed)
   if(anyNA(q[[v]])&&length(unique(observed))>1)method[v]<-'pmm'
  }
  # A constant training field is deterministically filled; no test labels involved.
  if(anyNA(q[[v]])&&!nzchar(method[v]))q[[v]]<-initial[[v]]
 }
 if('b11' %in% names(method) && method['b11']=='pmm')method['b11']<-'sap7_interval'
 pred<-matrix(1L,ncol(q),ncol(q),dimnames=list(names(q),names(q)));diag(pred)<-0L
 ignore<-rep(FALSE,nrow(d));ignore[test]<-TRUE
 list(data=q,initial=initial,method=method,predictorMatrix=pred,ignore=ignore,absent=absent)
}
sap7_check_mi_folds <- function(d) {
 fold <- folds(d,5L,SEED)
 rows <- rbindlist(lapply(sort(unique(fold)),function(k){
  train <- which(fold!=k); test <- which(fold==k)
  input <- sap7_mi_input(d,CAUSAL_X,train,test)
  if(!all(is.na(input$data$facility[test])) || !all(is.na(input$data$y[test])))
    stop('Held-out exposure or outcome visible in imputation input')
  rbindlist(lapply(names(input$method),function(v){
   x <- input$data[[v]][train]
   data.table(fold=k,variable=v,method=input$method[[v]],missing_train=sum(is.na(x)),
              observed_levels=if(is.factor(x))uniqueN(x[!is.na(x)])else NA_integer_)
  }))
 }))
 write_csv(rows,file.path(OUT,'sap7','MI_fold_inputs.csv'))
 if(any(rows$method=='polyreg' & rows$observed_levels>50,na.rm=TRUE))
   stop('Imputation input exceeds the polytomous method category limit. Inspect MI_fold_inputs.csv')
 invisible(rows)
}
mi_crossfit <- function(d,cfg,M=20,folds_to_run=1:5,seed=SEED,write_diagnostics=FALSE,recovery_dir=NULL) {
 if(!requireNamespace('mice',quietly=TRUE))stop('SAP7 multiple-imputation sensitivity requires the mice package')
 vars<-CAUSAL_X;sap7_require_columns(d,vars,'Multiple-imputation cohort')
 f<-folds(d,5,seed);results<-lapply(seq_len(M),function(m)data.table(e=rep(NA_real_,nrow(d)),m0=NA_real_,m1=NA_real_))
 logs<-list();traces<-list();settings<-list();absent_log<-list()
 iterations<-if(PROFILE=='full')20L else 2L
 if(write_diagnostics){
  signature<-sap7_review_signature(d,cfg,list(module='multiple_imputation',phase='point',
   folds=f,seed=seed,M=M,iterations=iterations,nnet=as.character(packageVersion('nnet'))))
  checkpoint_dir<-file.path(BASE,'cache',paste0('sap7_',PROFILE,'_MI'),signature)
 }else if(!is.null(recovery_dir)){
  signature<-sap7_hash(list(seed=seed,ids=d$id,weights=d$wt,fold=f))
  checkpoint_dir<-file.path(recovery_dir,signature)
 }
 resume<-write_diagnostics||!is.null(recovery_dir)
 if(resume)dir.create(checkpoint_dir,recursive=TRUE,showWarnings=FALSE)
 for(k in intersect(folds_to_run,sort(unique(f)))){
  train<-which(f!=k);test<-which(f==k)
  label<-as.character(k)
  if(resume){
   done_path<-file.path(checkpoint_dir,paste0('fold_',k,'.rds'))
   chain_path<-file.path(checkpoint_dir,paste0('chains_',k,'.rds'))
   done<-if(file.exists(done_path))readRDS(done_path)
   if(!is.null(done)){
    valid<-identical(done$signature,signature)&&identical(done$ids,d$id[test])&&length(done$p)==M&&
     all(vapply(done$p,function(x)identical(names(x),c('e','m0','m1'))&&nrow(x)==length(test)&&
      all(is.finite(as.matrix(x))),logical(1)))
    if(!valid)stop('Invalid MI fold checkpoint: ',done_path)
    for(m in seq_len(M))results[[m]][test,c('e','m0','m1'):=as.list(done$p[[m]])]
    logs[[label]]<-done$events;traces[[label]]<-done$trace
    settings[[label]]<-done$settings;absent_log[[label]]<-done$absent
    log_msg('sap7 MI restored fold ',k,'/5, seed ',seed)
    next
   }
  }
  log_msg('sap7 MI ',if(write_diagnostics)'point'else paste('refit seed',seed),' fold ',k,'/5 started')
  inputs<-sap7_mi_input(d,vars,train,test)
  # Choose mixture weights with the original nested training-only procedure BEFORE
  # outcome-assisted MI. Inner validation labels cannot leak through imputation.
  raw_train<-copy(d[train]);dp<-copy(raw_train);dp[,y:=facility]
  ep0<-fit_ensemble(dp,vars,cfg,seed+k);om0<-fit_ensemble(raw_train,c(vars,'facility'),cfg,seed+k)
  settings[[as.character(k)]]<-data.table(fold=k,propensity_tree_weight=ep0$alpha,outcome_tree_weight=om0$alpha)
  imp<-if(write_diagnostics&&file.exists(chain_path))readRDS(chain_path)
  if(is.null(imp))imp<-mice::mice(inputs$data,m=M,maxit=if(write_diagnostics)1L else iterations,
   method=inputs$method,predictorMatrix=inputs$predictorMatrix,data.init=inputs$initial,
   ignore=inputs$ignore,nnet.MaxNWts=10000L,seed=seed+100*k,printFlag=FALSE)
  if(write_diagnostics){
   if(!inherits(imp,'mids')||imp$m!=M||!identical(imp$ignore,inputs$ignore)||imp$iteration>iterations)
    stop('Invalid MI chain checkpoint: ',chain_path)
   if(!file.exists(chain_path))sap7_write_rds(imp,chain_path)
   log_msg('sap7 MI point fold ',k,'/5, iteration ',imp$iteration,'/',iterations)
   while(imp$iteration<iterations){
    imp<-mice::mice.mids(imp,maxit=1L,printFlag=FALSE,nnet.MaxNWts=10000L)
    sap7_write_rds(imp,chain_path)
    log_msg('sap7 MI point fold ',k,'/5, iteration ',imp$iteration,'/',iterations)
   }
  }
  if(length(inputs$absent))absent_log[[as.character(k)]]<-data.table(fold=k,variable=inputs$absent,reason='Entirely absent in training fold; not imputed')
  if(!is.null(imp$loggedEvents))logs[[as.character(k)]]<-cbind(fold=k,as.data.table(imp$loggedEvents))
  if(write_diagnostics)write_csv(if(length(logs))rbindlist(logs,fill=TRUE)else data.table(note='No logged imputation events'),file.path(OUT,'sap7','MI_logged_events.csv'))
  if(write_diagnostics&&!is.null(imp$chainMean)){
   a<-as.data.table(as.data.frame.table(imp$chainMean,responseName='chain_mean',stringsAsFactors=FALSE))
   setnames(a,names(a)[1:3],c('variable','iteration','imputation'));a[,fold:=k]
   a[,`:=`(iteration=as.integer(as.character(iteration)),imputation=as.character(imputation))]
   traces[[as.character(k)]]<-a[is.finite(chain_mean)]
  }
  for(m in seq_len(M)){
   filled<-mice::complete(imp,m);z<-copy(d)
   if(any(vapply(filled[,intersect(vars,names(filled)),drop=FALSE],anyNA,logical(1))))
    stop('Imputation left missing values in modelled covariates; inspect logged events rather than silently reverting to median replacement')
   for(v in intersect(vars,names(filled)))set(z,j=v,value=filled[[v]])
   # Unimputed structural absences remain subject to the original missing encoder.
   a<-copy(z[train]);v<-copy(z[test]);dp<-copy(a);dp[,y:=facility]
   ep<-list(tree=fit_fast_tree(dp,vars,cfg),logistic=fit_spline_logistic(dp,vars),alpha=ep0$alpha)
   om<-list(tree=fit_fast_tree(a,c(vars,'facility'),cfg),logistic=fit_spline_logistic(a,c(vars,'facility')),alpha=om0$alpha)
   results[[m]][test,e:=pred_ensemble(ep,v)]
   v[,facility:=0];results[[m]][test,m0:=pred_ensemble(om,v)]
   v[,facility:=1];results[[m]][test,m1:=pred_ensemble(om,v)]
  }
  if(resume){
   predictions<-lapply(results,function(x)x[test,.(e,m0,m1)])
   if(any(vapply(predictions,function(x)any(!is.finite(as.matrix(x))),logical(1))))
    stop('Non-finite MI point predictions in fold ',k)
   sap7_write_rds(list(signature=signature,ids=d$id[test],p=predictions,events=logs[[label]],
    trace=traces[[label]],settings=settings[[label]],absent=absent_log[[label]]),done_path)
   unlink(chain_path)
   log_msg('sap7 MI saved fold ',k,'/5, seed ',seed)
  }
 }
 expected<-which(f%in%folds_to_run)
 if(any(vapply(results,function(p)any(!is.finite(as.matrix(p[expected]))),logical(1))))stop('Non-finite imputed nuisance predictions')
 if(write_diagnostics){
  write_csv(if(length(logs))rbindlist(logs,fill=TRUE)else data.table(note='No logged imputation events'),file.path(OUT,'sap7','MI_logged_events.csv'))
  write_csv(if(length(absent_log))rbindlist(absent_log)else data.table(note='No entirely absent training-fold fields'),file.path(OUT,'sap7','MI_imputation_absent_fields.csv'))
  write_csv(rbindlist(settings),file.path(OUT,'sap7','MI_ensemble_settings.csv'))
  trace<-rbindlist(traces,fill=TRUE);write_csv(trace,file.path(OUT,'sap7','MI_chain_means.csv'))
  if(nrow(trace)&&any(trace$variable=='v438'))save_plot(ggplot(trace[variable=='v438'],aes(iteration,chain_mean,color=imputation,group=imputation))+
   geom_line(alpha=.5)+facet_wrap(~fold)+guides(color='none')+
   labs(x='Imputation iteration',y='Mean imputed maternal height (stored units)',title='Maternal-height imputation traces',
    caption='Trace inspection is required; finite estimates alone do not establish convergence.'),'sap7','Figure_MI_height_traces',10,7)
 }
 results
}
sap7_run_mi_sensitivity <- function(d,cfg) {
 M<-if(PROFILE=='full')20L else 2L
 if(!requireNamespace('mice',quietly=TRUE))stop('Install mice before rerunning SAP7 to complete the requested multiple-imputation sensitivity')
 p<-mi_crossfit(d,cfg,M,write_diagnostics=TRUE)
 values<-vapply(p,function(x)incremental(d,x,2)$risk_difference_per_1000,numeric(1))
 publication_table(data.table(imputation=seq_len(M),estimate_per_1000=values),'sap7','Table_MI_standardisation',
  'Training-fold multiple-imputation sensitivity',
  'Twenty imputations in full mode. Training exposure/outcome may predict missing covariates; held-out exposure/outcome are masked. Mixture weights are selected in raw training data before imputation, and components are refitted within each imputation. Ethnicity uses ten common named groups and a residual observed group across rounds. Survey year and log sampling weight are auxiliaries. Preceding intervals for first deliveries remain structural. This is a missing-data sensitivity under explicit conditional assumptions, not recovery of unmeasured confounders.')
 point<-data.table(target_id='multiple_imputation',estimate=mean(values),imputations=M,
  between_imputation_sd=sd(values),imputation_MCSE_approx=sd(values)/sqrt(M))
 options<-list(M=M,nnet=as.character(packageVersion('nnet')),iterations=if(PROFILE=='full')20L else 2L)
 revision<-sap7_review_signature(d,cfg,c(options,list(module='multiple_imputation',B=B_CAUSAL)))
 root<-file.path(BASE,'cache',paste0('sap7_',PROFILE,'_MI_nested'),revision)
 dir.create(root,recursive=TRUE,showWarnings=FALSE)
 one<-function(a,seed){
  path<-file.path(root,paste0(seed,'.rds'))
  if(file.exists(path)){
   saved<-readRDS(path)
   if(identical(saved$seed,seed)&&identical(saved$revision,revision)&&length(saved$value)==1L&&is.finite(saved$value))
    return(data.table(target_id='multiple_imputation',estimate=saved$value))
  }
  work<-file.path(root,paste0('folds_',seed))
  pp<-mi_crossfit(a,cfg,M,seed=seed,recovery_dir=work)
  value<-mean(vapply(pp,function(x)incremental(a,x,2)$risk_difference_per_1000,numeric(1)))
  if(!is.finite(value))stop('Non-finite pooled nested imputation estimate')
  sap7_write_rds(list(seed=seed,revision=revision,value=value),path)
  unlink(work,recursive=TRUE)
  data.table(target_id='multiple_imputation',estimate=value)
 }
 rows<-sap7_review_refits(d,cfg,'multiple_imputation','multiple_imputation',one,options=options)
 table<-sap7_interval_table(point,rows)
 publication_table(table,'sap7','Table_MI_nested_uncertainty','Nested imputation and nuisance-refitting uncertainty',
  'Each rescaled PSU draw reruns training-fold imputation, mixture-weight selection and nuisance component fits. The interval includes resampling and imputation Monte Carlo variation. Between-imputation SD and its approximate Monte Carlo SE are diagnostics, not substitutes for this interval. Review logged events and chain traces; these do not prove the missingness assumptions.')
 if(table$successful<ceiling(.95*B_CAUSAL))stop('Multiple-imputation sensitivity has fewer than 95% finite nested refits')
 invisible(table)
}
run_causal_imputation_extension <- function() {
 for(f in c('sap07_causal.R','11_sap7_safeguards.R','11_sap7_inputs.R','14_sap7_review.R','14_sap7_secondary.R'))source(file.path(BASE,'R',f))
 lock<-sap7_acquire_lock();on.exit(unlink(lock,recursive=TRUE),add=TRUE)
 ensure_sap7_birth_cache();d<-sap7_prepare_inputs()$primary
 sap7_check_mi_folds(d)
 cfg<-list(trees=if(PROFILE=='full')300L else 30L,depth=2L,leaf=50L,rate=.03)
 # A standalone recovery can close the interrupted run only when the saved
 # primary results belong to these inputs and this learner configuration.
 dest<-file.path(OUT,'sap7')
 scope_path<-file.path(dest,'implementation_scope.csv')
 stamp<-file.path(dest,'primary_refit_bootstrap.csv.signature')
 scope<-if(file.exists(scope_path))fread(scope_path)
 linked<-is.data.frame(scope)&&!anyDuplicated(scope$module)&&
  all(c('primary_and_secondary_refits','multiple_imputation','table_notes')%in%scope$module)&&
  file.exists(stamp)&&identical(readLines(stamp,warn=FALSE),sap7_checkpoint_signature(d,cfg))
 update<-function(name,state,message=''){
  if(!linked)return(invisible(NULL))
  scope[module==name,`:=`(status=state,detail=message)]
  tmp<-tempfile(tmpdir=dest);on.exit(unlink(tmp));fwrite(scope,tmp,na='NA')
  sap7_replace_file(tmp,scope_path)
 }
 stage<-'multiple_imputation'
 tryCatch({
  update(stage,'running')
  sap7_run_mi_sensitivity(d,cfg)
  update(stage,'executed','Nested imputation and nuisance refits passed the success gate.')
  stage<-'table_notes';update(stage,'running')
  sap7_table_notes();update(stage,'executed')
 },error=function(e){
  update(stage,'failed',conditionMessage(e))
  if(linked)mark_status('sap7','executed_secondary_incomplete',conditionMessage(e))
  stop(e)
 })
 if(linked){
  complete<-all(scope$status %in% c('executed','not_estimable'))
  finish_sap('sap7','See implementation_scope.csv and the imputation diagnostics.',
   analysis_status=if(PROFILE!='full')'integration_only'else if(!complete)'executed_secondary_incomplete'else NULL)
  if(PROFILE=='full'&&!isTRUE(fread(file.path(dest,'reporting_status.csv'))$rendered[1L]))
   stop('Imputation finished; cohort flow rendering failed. See reporting_status.csv.')
 }
}
