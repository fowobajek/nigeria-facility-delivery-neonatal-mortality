# Exploratory evaluation of fold-frozen allocation rules. The cost budget is
# measured per cohort member, with unit cost for each additional facility birth.
capacity_rule <- function(score,e,w,capacity=.2,cost=1) {
  q <- data.table(score=score,cost=w*(1-e)*cost)
  q <- q[is.finite(score)&is.finite(cost)&cost>0,.(cost=sum(cost)),by=score][order(-score)]
  budget <- capacity*sum(w)
  if(!nrow(q)||budget<=0)return(list(threshold=Inf,fraction=0))
  if(sum(q$cost)<=budget)return(list(threshold=min(q$score),fraction=1))
  j <- which(cumsum(q$cost)>=budget)[1L]
  before <- sum(q$cost[seq_len(j-1L)])
  list(threshold=q$score[j],fraction=(budget-before)/q$cost[j])
}
apply_capacity <- function(score,rule) as.numeric(score>rule$threshold)+as.numeric(score==rule$threshold)*rule$fraction
sap7_policy_gate <- function(d) {
 g<-d[,.(events=sum(y),nonevents=sum(1-y)),by=facility]
 nrow(g)==2 && all(g$events>=100 & g$nonevents>=100)
}
policy_once <- function(d,cfg,seed=SEED) {
  f <- folds(d,5,seed)
  vars <- c('maternal_birth_age','prior_loss','b0','v106','v190','v025','zone')
  output <- list()
  scenarios <- data.table(name=c('capacity10','capacity20','capacity30','rural_cost'),
    capacity=c(.1,.2,.3,.2),rural_cost=c(1,1,1,1.5))
  for(k in sort(unique(f))){
    tr <- copy(d[f!=k]); te <- copy(d[f==k])
    ip <- causal_crossfit(tr,cfg=cfg,seed=seed+k)
    dp <- copy(tr); dp[,y:=facility]
    ep <- fit_ensemble(dp,CAUSAL_X,cfg,seed+k)
    om <- fit_ensemble(tr,c(CAUSAL_X,'facility'),cfg,seed+k)
    e <- pred_ensemble(ep,te)
    v <- copy(te); v[,facility:=0]; m0 <- pred_ensemble(om,v)
    v[,facility:=1]; m1 <- pred_ensemble(om,v)
    supported <- ip$e>=.05 & ip$e<=.95
    if(!sap7_policy_gate(tr[supported]))stop('Insufficient within-fold supported events for policy learning')
    tau <- ip$m1-ip$m0+tr$facility/ip$e*(tr$y-ip$m1)-(1-tr$facility)/(1-ip$e)*(tr$y-ip$m0)
    pp <- fit_prep(tr[supported],vars)
    x <- as.data.frame(bake(pp,tr)); xx <- as.data.frame(bake(pp,te))
    names(x) <- names(xx) <- make.names(names(x),unique=TRUE)
    w <- weights_round(tr)
    forest <- ranger::ranger(x=x[supported,,drop=FALSE],y=tau[supported],case.weights=w[supported],
      num.trees=if(PROFILE=='full')500L else 50L,min.node.size=100,num.threads=1,seed=seed+k)
    td <- x[supported,,drop=FALSE]
    td$benefit <- -as.numeric(predict(forest,td,num.threads=1)$predictions)
    tree <- rpart::rpart(benefit~.,data=td,weights=w[supported],
      control=rpart::rpart.control(maxdepth=2,minbucket=200,cp=0,xval=0))
    train_scores <- list(policy_tree=as.numeric(predict(tree,x)),predicted_risk=ip$e*ip$m1+(1-ip$e)*ip$m0,
                         low_access=1-ip$e,random=rep(0,nrow(tr)))
    scores <- list(policy_tree=as.numeric(predict(tree,xx)),predicted_risk=e*m1+(1-e)*m0,
                   low_access=1-e,random=rep(0,nrow(te)))
    dr <- m1-m0+te$facility/e*(te$y-m1)-(1-te$facility)/(1-e)*(te$y-m0)
    for(j in seq_len(nrow(scenarios))){
      s <- scenarios[j]
      cost <- ifelse(tr$v025 %in% 'rural',s$rural_cost,1)
      cost_test <- ifelse(te$v025 %in% 'rural',s$rural_cost,1)
      for(n in names(scores)){
        rank <- train_scores[[n]]/cost
        rank[!supported] <- -Inf
        if(n=='policy_tree')rank[train_scores[[n]]<=0] <- -Inf
        rule <- capacity_rule(rank,ip$e,w,s$capacity,cost)
        alloc <- apply_capacity(scores[[n]]/cost_test,rule)*(e>=.05 & e<=.95)
        delta <- (1-e)*alloc
        output[[length(output)+1L]] <- data.table(id=te$id,year=te$year,wt=te$wt,psu=te$psu,state=te$state,
          v025=te$v025,v190=te$v190,v106=te$v106,zone=te$zone,prior_loss=te$prior_loss,
          maternal_age_group=cut(te$maternal_birth_age,c(-Inf,20,35,Inf),right=FALSE,labels=c('Under 20','20–34','35 or older')),
          scenario=s$name,policy=n,contribution=dr*delta,additional_facility=delta,
          cost=delta*cost_test)
      }
    }
  }
  rbindlist(output)
}
sap7_policy_values <- function(q) {
  values <- q[,.(estimate=1000*wm(contribution,weights_round(.SD)),additional_facility=wm(additional_facility,weights_round(.SD)),
       cost=wm(cost,weights_round(.SD))),by=.(scenario,policy)]
  values[,reference:='frozen_baseline']
  pairs <- merge(values[policy=='policy_tree'],values[policy!='policy_tree'],by='scenario',suffixes=c('','_ref'))
  pairs <- pairs[,.(scenario,policy,reference=policy_ref,estimate=estimate-estimate_ref,
                    additional_facility=additional_facility-additional_facility_ref,cost=cost-cost_ref)]
  rbindlist(list(values,pairs),use.names=TRUE)[,target_id:=paste(scenario,policy,reference,sep='_')]
}
sap7_run_policy <- function(d,cfg) {
  gate <- d[,.(events=sum(y),nonevents=sum(1-y)),by=facility]
  publication_table(gate,'sap7','Table_policy_feasibility','Exposure-arm outcome support')
  if(!sap7_policy_gate(d))return('not_estimable')
  q <- policy_once(d,cfg)
  point <- sap7_policy_values(q)
  publication_table(point,'sap7','Table_policy_values','Held-out policy differences per 1,000 live births',
    'Reference identifies the comparison rule. Additional facility coverage and cost are differences on their original scales.')
  primary <- q[scenario=='capacity20']
  subgroups <- rbindlist(lapply(c('v025','v190','v106','zone','prior_loss','maternal_age_group'),function(g)
    primary[,.(additional_facility=wm(additional_facility,weights_round(.SD)),n=.N),
      by=.(policy,level=as.character(get(g)))][,group:=g]),fill=TRUE)
  publication_table(subgroups,'sap7','Table_policy_subgroups','Held-out additional facility use by subgroup')
  geo <- primary[policy=='policy_tree',.(n=.N,PSUs=uniqueN(psu),share=wm(additional_facility,wt)),by=.(year,state)]
  geo[n<100 | PSUs<10,share:=NA_real_]
  publication_table(geo,'sap7','Table_policy_state_allocation','Modelled additional facility-delivery shares by state',
    'Depth-two rule trained with a 20% budget. Descriptive allocation under hypothetical conditions.')
  if(!exists('BOUNDARIES',inherits=TRUE))boundaries<-load_boundaries()else boundaries<-BOUNDARIES
  limits<-range(100*geo$share,finite=TRUE)
  for(yr in unique(geo$year)){
    map<-boundaries[[as.character(yr)]]
    map<-map[map$REGVAR=='shstate',]; a<-geo[year==yr]; idx<-match(map$state,a$state)
    if(nrow(map)!=37L||anyNA(idx))stop('Policy allocation state crosswalk incomplete')
    map$value<-100*a$share[idx]
    save_plot(ggplot(map)+geom_sf(aes(fill=value),color='white',linewidth=.15)+
      scale_fill_viridis_c(limits=limits,name='Additional facility use (pp)',na.value='grey85')+theme_void()+
      labs(title=paste('Hypothetical additional facility use',yr)),
      'sap7',paste0('Figure_state_policy_allocation_',yr),7,6)
  }
  point[,primary:=FALSE]
  one <- function(a,seed)sap7_policy_values(policy_once(a,cfg,seed))[,.(target_id,estimate)]
  draws <- sap7_review_refits(d,cfg,'policy',point$target_id,one,B=B_REFIT)
  tab <- sap7_interval_table(point,draws,B=B_REFIT,simultaneous=TRUE)
  publication_table(tab,'sap7','Table_policy_uncertainty','Exploratory held-out stochastic-policy comparisons',
    'Risk difference per 1,000 versus each fold’s frozen baseline propensity policy. The depth-two tree offers additional facility use only for a positive predicted benefit and may underspend its budget. Highest-risk, low-access and random rules use the same available training budget. Held-out allocation may differ. Rural cost scenario assumes 1.5 resource units per additional rural facility birth. All rules restrict offers to baseline propensity 0.05–0.95. Intervals refit the learners and rules and include a simultaneous family across rules and budgets. These comparisons require unverified causal assumptions.')
  fig <- tab[scenario=='capacity20' & reference=='frozen_baseline']
  save_plot(ggplot(fig,aes(estimate,policy))+geom_vline(xintercept=0,linetype=2)+
    geom_segment(aes(x=lower,xend=upper,yend=policy))+geom_point()+
    labs(x='Adjusted difference per 1,000 live births (pointwise 95% interval)',y=NULL),
    'sap7','Figure_policy_values')
  if(any(tab$interval_status!='pointwise' | tab$simultaneous_status!='max_standardised_bootstrap'))stop('Incomplete policy intervals')
  'executed'
}
run_causal_policy_extension <- function() {
  for(f in c('sap07_causal.R','11_sap7_safeguards.R','11_sap7_inputs.R','14_sap7_review.R','14_sap7_secondary.R'))
    source(file.path(BASE,'R',f))
  lock<-sap7_acquire_lock();on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  ensure_sap7_birth_cache()
  d<-sap7_prepare_inputs()$primary
  cfg<-list(trees=if(PROFILE=='full')300L else 30L,depth=2L,leaf=50L,rate=.03)
  status<-sap7_run_policy(d,cfg)
  sap7_table_notes()
  if(status=='not_estimable')log_msg('SAP7 policy is not estimable under its prespecified support rule')
}
