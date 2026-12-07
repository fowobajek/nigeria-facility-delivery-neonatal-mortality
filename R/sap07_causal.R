# Observed-data standardisation, with causal interpretation conditional on assumptions.
# q_delta depends on e: primary bootstrap refits both nuisance functions.
weighted_logloss <- function(y,p,w) -wm(y*log(clamp(p))+(1-y)*log1p(-clamp(p)),w)
fit_ensemble <- function(d,vars,cfg,seed=SEED) {
 missing<-setdiff(vars,names(d));if(length(missing))stop('Missing nuisance-model predictors: ',paste(missing,collapse=', '))
 f<-folds(d,3,seed);pt<-pl<-rep(NA_real_,nrow(d));for(k in sort(unique(f))){a<-d[f!=k];v<-d[f==k];mt<-fit_fast_tree(a,vars,cfg);ml<-fit_spline_logistic(a,vars);pt[f==k]<-pred_fast_tree(mt,v);pl[f==k]<-pred_spline_logistic(ml,v)};mix<-seq(0,1,.1);loss<-vapply(mix,function(a)weighted_logloss(d$y,a*pt+(1-a)*pl,weights_round(d)),numeric(1));alpha<-mix[which.min(loss)];list(tree=fit_fast_tree(d,vars,cfg),logistic=fit_spline_logistic(d,vars),alpha=alpha,cv_loss=min(loss))
}
pred_ensemble <- function(m,d) clamp(m$alpha*pred_fast_tree(m$tree,d)+(1-m$alpha)*pred_spline_logistic(m$logistic,d))
causal_crossfit <- function(d,vars=CAUSAL_X,cfg=list(trees=200,depth=2,leaf=50,rate=.03),seed=SEED) {
 missing<-setdiff(c(vars,'facility','y','psu','strata','year','wt'),names(d));if(length(missing))stop('Missing SAP7 inputs: ',paste(missing,collapse=', '))
 f<-folds(d,5,seed);out<-data.table(e=rep(NA_real_,nrow(d)),m0=NA_real_,m1=NA_real_,fold=f);settings<-list()
 for(k in sort(unique(f))){tr<-copy(d[f!=k]);va<-copy(d[f==k]);dp<-copy(tr);dp[,y:=facility];ep<-fit_ensemble(dp,vars,cfg,seed+k);om<-fit_ensemble(tr,c(vars,'facility'),cfg,seed+k);out[f==k,e:=pred_ensemble(ep,va)];va[,facility:=0];out[f==k,m0:=pred_ensemble(om,va)];va[,facility:=1];out[f==k,m1:=pred_ensemble(om,va)];settings[[as.character(k)]]<-data.table(fold=k,propensity_tree_weight=ep$alpha,outcome_tree_weight=om$alpha,propensity_cv_logloss=ep$cv_loss,outcome_cv_logloss=om$cv_loss)}
 if(any(!is.finite(as.matrix(out[,.(e,m0,m1)]))))stop('Non-finite cross-fitted nuisance predictions')
 attr(out,'ensemble_settings')<-rbindlist(settings);out
}
incremental <- function(d,p,delta=c(1,1.5,2,3)) {
 w<-weights_round(d);rbindlist(lapply(delta,function(a){q<-a*p$e/(1-p$e+a*p$e);natural<-p$e*p$m1+(1-p$e)*p$m0;policy<-q*p$m1+(1-q)*p$m0;data.table(odds_multiplier=a,natural_risk=wm(natural,w),standardised_risk=wm(policy,w),risk_difference_per_1000=1000*wm(policy-natural,w),natural_facility=wm(p$e,w),policy_facility=wm(q,w),additional_facility=wm(q-p$e,w))}))
}
run_sap7 <- function(primary_only=FALSE) {
 source(file.path(BASE,'R','11_sap7_safeguards.R'))
 source(file.path(BASE,'R','11_sap7_inputs.R'))
 source(file.path(BASE,'R','14_sap7_review.R'))
 source(file.path(BASE,'R','14_sap7_secondary.R'))
 source(file.path(BASE,'R','extensions','causal_policy.R'))
 source(file.path(BASE,'R','extensions','causal_imputation.R'))
 sap<-'sap7';lock<-sap7_acquire_lock();on.exit(unlink(lock,recursive=TRUE),add=TRUE)
 for(pkg in c('xgboost','glmnet','Matrix','knitr','mice','xml2','rpart','ranger'))if(!requireNamespace(pkg,quietly=TRUE))stop('SAP7 requires package: ',pkg)
 # Archive rendered/statistical reports only on a future explicit run; retain checkpoints.
 previous<-list.files(file.path(OUT,sap),pattern='^(Table_|Figure_|secondary_|nuisance_calibration|crossfit_support|MI_|policy_refit_bootstrap|policy_not_estimable|reporting_status|.*_refit_diagnostics[.]csv$)',full.names=TRUE)
 sap7_review_archive(previous,'Previous reports superseded by the publication-review pipeline')
 start_sap(sap);module_status<-sap7_module_tracker()
 stopifnot(length(CORES)==1L,is.finite(CORES),CORES>=1,CORES==floor(CORES),
           length(B_CAUSAL)==1L,is.finite(B_CAUSAL),B_CAUSAL>=1,B_CAUSAL==floor(B_CAUSAL))
 ensure_sap7_birth_cache()
 inputs<-sap7_prepare_inputs(report=TRUE);d<-inputs$primary
 sap7_require_columns(d,unique(c('id','year','psu','strata','wt','facility','y',CAUSAL_X)),'SAP7 analytic cohort',TRUE)
 assert_unique(d,'id','SAP7 analytic cohort')
 if(!nrow(d)||any(!is.finite(d$wt)|d$wt<=0)||any(!d$y%in%0:1)||any(!d$facility%in%0:1))stop('Invalid SAP7 outcome, exposure or sampling weights')
 cohort_table(d,sap);missing_table(d,CAUSAL_X,sap)
 sap7_check_mi_folds(d)
 # Fixed learner budget declared independently of target outcomes; stacking is nested.
 cfg<-list(trees=if(PROFILE=='full')300L else 30L,depth=2L,leaf=50L,rate=.03)
 path<-file.path(OUT,sap,'primary_refit_bootstrap.csv')
 checkpoint<-sap7_prepare_checkpoint(path,sap7_checkpoint_signature(d,cfg),B_CAUSAL)
 write_csv(as.data.table(cfg),file.path(OUT,sap,'nuisance_configuration.csv'));p<-causal_crossfit(d,cfg=cfg);saveRDS(list(id=d$id,p=p),file.path(BASE,'cache',paste0(sap,'_',PROFILE,'_nuisance.rds')));write_csv(attr(p,'ensemble_settings'),file.path(OUT,sap,'ensemble_settings.csv'));est<-incremental(d,p);publication_table(est,sap,'Table_standardisation','Adjusted incremental facility-delivery standardisation','Observed-data functional among surviving respondents’ reported live births, standardised to an equal mixture of survey-round populations. Causal effects and national deaths averted are not identified without additional assumptions.');stopifnot(abs(est[odds_multiplier==1,risk_difference_per_1000])<1e-8)
 module_status('nuisance_diagnostics','running')
 sap7_report_diagnostics(d,p);module_status('nuisance_diagnostics','executed','Out-of-fold calibration and support by year/exposure; counterfactual calibration is not observable')
 module_status('geographic_maps','running')
 map_error<-tryCatch({sap7_report_geography(d,p);NULL},error=function(e)conditionMessage(e))
 module_status('geographic_maps',if(is.null(map_error))'executed'else'failed',
  if(is.null(map_error))'Descriptive survey-matched state predictions and conceptual DAG; no effect/allocation maps'else map_error)
 if(!is.null(map_error))log_msg('sap7 geography/DAG warning: ',map_error)
 write_csv(data.table(learner=c('xgboost','spline_ridge'),min_child_weight=c(5,NA_real_),ridge_lambda=c(1,.01),
  nominal_leaf_argument_used=c(FALSE,FALSE)),file.path(OUT,sap,'nuisance_effective_configuration.csv'))
 diag<-data.table(exposure=d$facility,e=p$e,wt=weights_round(d));over<-diag[,.(n=.N,min_e=min(e),p01_e=quantile(e,.01),p99_e=quantile(e,.99),max_e=max(e),effective_n=neff(wt),weighted_e=wm(e,wt)),by=exposure];publication_table(over,sap,'Table_overlap','Propensity support by observed delivery setting','p01_e and p99_e are unweighted empirical quantiles; weighted_e uses survey weights. effective_n is the Kish survey-weight effective n, not a propensity-weight effective n.');save_plot(ggplot(diag,aes(e,weight=wt,fill=factor(exposure)))+geom_histogram(bins=30,position='identity',alpha=.5)+labs(x='Out-of-fold facility-delivery probability',y='Weighted mass',fill='Facility delivery'),sap,'Figure_propensity_support')
 natural<-est[odds_multiplier==1,natural_risk];publication_table(data.table(observed_neonatal_risk=wm(d$y,weights_round(d)),standardised_natural_risk=natural,observed_facility=wm(d$facility,weights_round(d)),predicted_facility=wm(p$e,weights_round(d))),sap,'Table_natural_course','Natural-course agreement')
 # One set of nuisance refits supplies the original contrast and all secondary domains.
 module_status('primary_and_secondary_refits','running')
 catalog<-sap7_target_catalog(d);point<-sap7_target_estimates(d,p,catalog)
 fixed<-sap7_fixed_targets(d,p)
 write_csv(point,file.path(OUT,sap,'secondary_target_catalog.csv'))
 one<-function(a,seed){pp<-causal_crossfit(a,cfg=cfg,seed=seed)
  rbindlist(list(sap7_target_estimates(a,pp,catalog,bootstrap=TRUE)[,.(target_id,estimate,error)],
    sap7_fixed_targets(a,pp)[,.(target_id,estimate)]),use.names=TRUE,fill=TRUE)}
 bundle<-sap7_review_refits(d,cfg,'standardisation',c(catalog$target_id,fixed$target_id),one,options=list(catalog=as.data.frame(catalog)))
 b<-bundle[target_id=='primary',.(replicate,estimate,error)]
 sap7_write_checkpoint(b,path,B_CAUSAL)
 if(sum(is.finite(b$estimate))<ceiling(.95*B_CAUSAL))stop('Fewer than 95% successful primary nuisance refits; inspect standardisation_refit_diagnostics.csv')
 intervals<-sap7_interval_table(point,bundle[target_id %in% point$target_id],simultaneous=TRUE)
 fixed_ci<-sap7_interval_table(fixed,bundle[target_id %in% fixed$target_id],simultaneous=TRUE)
 publication_table(fixed_ci,sap,'Table_fixed_policy_and_overlap','Fold-frozen stochastic and support-restricted comparisons',
  'Risk differences per 1,000 live births. Frozen odds doubling versus frozen usual odds uses augmented inverse-probability scoring on held-out births. Supported facility versus nonfacility restricts to estimated propensity 0.05–0.95. Overlap facility versus nonfacility tilts by e(1−e). Each represented survey receives equal total weight. The support and weighting targets depend on the estimated propensity. Intervals refit both nuisance models and use a separate simultaneous family for these three comparisons. Causal interpretation requires exchangeability.')
 module_status('fixed_policy_and_overlap',if(all(fixed_ci$simultaneous_status=='max_standardised_bootstrap'))'executed'else'incomplete')
 main<-intervals[target_id=='primary']
 publication_table(main[,.(estimate,lower,upper,successful,failed,requested)],sap,'Table_primary_contrast',
  'Primary adjusted risk difference per 1000 live births',
  'Full nuisance-refitting rescaled PSU bootstrap. This is an observed-data standardisation contrast, not an identified causal effect. Integration runs do not provide publication uncertainty.')
 note<-'Secondary estimates use the same full nuisance refits as the primary contrast. Pointwise 95% percentile intervals and approximate simultaneous max-standardised bootstrap intervals across the reported secondary family are distinct. No subgroup ranking or interaction test is implied. Targets retain an equal mixture of their represented survey rounds.'
 publication_table(intervals[primary==FALSE],sap,'Table_secondary_uncertainty','Secondary standardisation with uncertainty',note)
 write_csv(intervals[group%in%c('v025','v190','v106','zone')],file.path(OUT,sap,'secondary_subgroup_standardisation.csv'))
 write_csv(intervals[group=='year'],file.path(OUT,sap,'secondary_2024_standardisation.csv'))
 sap7_forest(intervals)
 all_secondary_ok<-all(intervals$successful>=ceiling(.95*B_CAUSAL))&&all(intervals[primary==FALSE&is.finite(estimate),simultaneous_status]=='max_standardised_bootstrap')
 module_status('primary_and_secondary_refits',if(all_secondary_ok)'executed'else'incomplete','Primary percentile interval; secondary pointwise and simultaneous intervals; explicit failed-target counts')
 if (primary_only) {
  mark_status(sap, if (PROFILE=='full') 'primary_stage_complete' else 'integration_only',
              'Primary and shared secondary refits completed. See implementation_scope.csv for diagnostics.')
  return(invisible(main))
 }
 grid<-CJ(prevalence_difference=c(.1,.2,.3),outcome_RR=c(1.5,2,3),direction=c(-1,1));shift<-est[odds_multiplier==2,additional_facility];grid[,bias_per_1000:=direction*1000*shift*natural*(outcome_RR-1)*prevalence_difference];grid[,scenario_adjusted_contrast:=est[odds_multiplier==2,risk_difference_per_1000]-bias_per_1000];publication_table(grid,sap,'Table_unmeasured_risk_scenarios','Illustrative unmeasured obstetric-risk scenarios','First-order additive bias approximation: change in facility prevalence × baseline risk × (RR−1) × prevalence imbalance, with both directions. These assumed parameters are not measured; this is not an identified correction or a substitute for a selection model.')
 run_module<-function(name,action){
  module_status(name,'running')
  tryCatch({
   result<-action()
   module_status(name,if(identical(result,'not_estimable'))'not_estimable'else'executed')
  },error=function(e){module_status(name,'failed',conditionMessage(e));log_msg('sap7 ',name,' failed: ',conditionMessage(e))})
 }
 run_module('misclassification_and_livebirth_selection',function()sap7_bias_tables(d,p))
 sap7_run_sensitivities(d,cfg,module_status)
 run_module('short_followup_survival',function()sap7_survival_sensitivity(inputs$eligible,cfg))
 run_module('policy_learning',function()sap7_run_policy(d,cfg))
 module_status('multiple_imputation','running','Twenty training-fold imputations and nested PSU refits in full mode')
 mi_error<-tryCatch({sap7_run_mi_sensitivity(d,cfg);NULL},error=function(e)conditionMessage(e))
 module_status('multiple_imputation',if(is.null(mi_error))'executed'else'failed',
  if(is.null(mi_error))'Nested imputation/nuisance bootstrap completed; inspect chain diagnostics and missingness assumptions'else mi_error)
 if(!is.null(mi_error))log_msg('sap7 multiple-imputation warning: ',mi_error)
 run_module('table_notes',sap7_table_notes)
 modules<-module_status()
 incomplete<-any(modules$status%in%c('pending','running','failed','incomplete','not_in_this_run'))
 finish_sap(sap,'Observed-data risk contrasts among reported live births. Consult implementation_scope.csv for each module, diagnostic failures and support limits. Review reporting_status.csv before submission.',
  analysis_status=if(PROFILE!='full')'integration_only'else if(incomplete)'executed_secondary_incomplete'else'executed_pending_scientific_review')
}
