TIMEVALID <- c('b4','b0','maternal_birth_age','bord','b11','first_birth','prior_loss','birth_month','birth_year','v438')

CONTEXT <- c('v106','v190','v025','v130','v131','v714','v501','zone')

CAUSAL_X <- unique(c(TIMEVALID,CONTEXT,'m10'))

fit_prep <- function(d,vars) {
 vars<-intersect(unique(vars),names(d));spec<-list();columns<-character()
 for(v in vars){x<-d[[v]]
  if(all(is.na(x)))next
  if(is.character(x)||is.factor(x)||is.logical(x)){
   z<-as.character(x);z[is.na(z)]<-'__missing__';lev<-sort(unique(z));if(length(lev)<2)next
   # Retain substantive labels; regularisation handles rare categories.
   lev<-unique(c(lev,'__missing__','__novel__'));spec[[v]]<-list(type='cat',levels=lev)
  }else{z<-as.numeric(x);med<-median(z,na.rm=TRUE);z[!is.finite(z)]<-med;s<-sd(z);if(!is.finite(s)||s==0)next;spec[[v]]<-list(type='num',median=med,mean=mean(z),sd=s)}
 };structure(list(spec=spec),class='dhs_prep')
}

bake <- function(prep,d) {
 xs<-lapply(names(prep$spec),function(v){s<-prep$spec[[v]];x<-if(v%in%names(d))d[[v]]else rep(NA,nrow(d));if(s$type=='num'){z<-as.numeric(x);miss<-!is.finite(z);z[miss]<-s$median;r<-cbind((z-s$mean)/s$sd,as.numeric(miss));colnames(r)<-c(v,paste0(v,'_missing'));r}else{z<-as.character(x);z[is.na(z)]<-'__missing__';z[!z%in%s$levels]<-'__novel__';r<-outer(z,s$levels,'==')*1;colnames(r)<-paste0(v,'=',s$levels);r}})
 if(!length(xs))stop('No usable predictors');m<-do.call(cbind,xs);storage.mode(m)<-'double';m
}

folds <- function(d,k=5,seed=SEED) {set.seed(seed);u<-unique(d[,.(psu,strata)]);u[,fold:={v<-rep(sample.int(k),length.out=.N);v[sample.int(.N)]},by=strata];u$fold[match(d$psu,u$psu)]}

clamp <- function(p) pmin(pmax(as.numeric(p),1e-8),1-1e-8)

metrics <- function(y,p,w) {
 p<-clamp(p);o<-data.table(y=y,p=p,w=w)[is.finite(y)&is.finite(w)&w>0];y<-o$y;p<-o$p;w<-o$w
 z<-o[,.(pos=sum(w*y),neg=sum(w*(1-y))),by=p][order(p)];tp<-sum(z$pos);tn<-sum(z$neg)
 auc<-if(tp>0&&tn>0)sum(z$pos*(cumsum(z$neg)-z$neg/2))/(tp*tn)else NA_real_
 z<-z[order(-p)];ap<-if(tp>0)sum(z$pos/tp*cumsum(z$pos)/cumsum(z$pos+z$neg))else NA_real_
 lp<-qlogis(p);cal<-tryCatch(suppressWarnings(glm(y~lp,weights=w/mean(w),family=quasibinomial())),error=function(e)NULL)
 data.table(n=length(y),events=sum(y),effective_n=neff(w),prevalence=wm(y,w),brier=wm((y-p)^2,w),logloss=-wm(y*log(p)+(1-y)*log1p(-p),w),auroc=auc,average_precision=ap,calibration_intercept=if(is.null(cal))NA_real_ else coef(cal)[1],calibration_slope=if(is.null(cal))NA_real_ else coef(cal)[2])
}

fit_fast_tree <- function(d,vars,cfg) {
 pp<-fit_prep(d,vars);x<-Matrix::Matrix(bake(pp,d),sparse=TRUE);w<-weights_round(d);dm<-xgboost::xgb.DMatrix(x,label=d$y,weight=w/mean(w));m<-xgboost::xgb.train(params=list(objective='binary:logistic',max_depth=cfg$depth,eta=cfg$rate,subsample=1,colsample_bytree=1,nthread=1,tree_method='hist',min_child_weight=5,lambda=1,seed=SEED),data=dm,nrounds=cfg$trees,verbose=0);list(prep=pp,model=m)
}

pred_fast_tree <- function(m,d) clamp(predict(m$model,xgboost::xgb.DMatrix(Matrix::Matrix(bake(m$prep,d),sparse=TRUE))))

fit_spline_logistic <- function(d,vars) {
 pp<-fit_prep(d,vars);x<-bake(pp,d);sp<-list();for(v in names(pp$spec))if(pp$spec[[v]]$type=='num'&&length(unique(x[,v]))>5){b<-splines::ns(x[,v],df=3);sp[[v]]<-list(knots=attr(b,'knots'),Boundary.knots=attr(b,'Boundary.knots'));colnames(b)<-paste0(v,'_spline',1:ncol(b));x<-cbind(x,b)};m<-glmnet::glmnet(x,d$y,weights=weights_round(d),family='binomial',alpha=0,lambda=.01,standardize=FALSE);list(prep=pp,splines=sp,model=m)
}

pred_spline_logistic <- function(m,d) {x<-bake(m$prep,d);for(v in names(m$splines)){s<-m$splines[[v]];b<-splines::ns(x[,v],knots=s$knots,Boundary.knots=s$Boundary.knots);colnames(b)<-paste0(v,'_spline',1:ncol(b));x<-cbind(x,b)};clamp(predict(m$model,x,s=.01,type='response'))}
