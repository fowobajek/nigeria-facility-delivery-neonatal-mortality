`%||%` <- function(x,y) if(is.null(x))y else x

raw <- function(y,r) {p<-file.path(BASE,'cache',paste0('raw_',y,'_',r,'.rds'));if(file.exists(p))readRDS(p)else NULL}

clean_feature <- function(x) {
 labs<-attr(x,'labels');bad<-labs[grepl("don't know|dont know|^dk$|missing|inconsistent|not applicable|not present|refused|flagged|out of plausible|not weighed",names(labs),ignore.case=TRUE)]
 if(is.numeric(x)){z<-num(x);z[z%in%bad]<-NA_real_}else z<-as.character(x)
 if(length(labs)>0){z<-as.character(haven::as_factor(x));z[num(x)%in%bad]<-NA_character_;z<-tolower(trimws(z))}
 if(grepl('^NA([ -]|$)',attr(x,'label')%||%'',ignore.case=TRUE))z[]<-NA
 z
}

numeric_features<-c('b11','bord','v012','v133','v201','v212','v438','v445','v715','v730','mv012','mv133','hv009','hv012','hv013','hv220','hv216','m14','m13','fw104','fw107','fw110')

features <- function(d,vars) {
 o<-data.table(row=seq_len(nrow(d)))
 for(v in intersect(vars,names(d))){
  x<-d[[v]];z<-clean_feature(x)
  if(v%in%numeric_features){z<-num(x);labs<-attr(x,'labels');bad<-labs[grepl("don't know|^dk$|missing|inconsistent|not applicable|not weighed|flagged|not present|refused|out of plausible",names(labs),ignore.case=TRUE)];z[z%in%bad]<-NA_real_;if(grepl('^NA([ -]|$)',attr(x,'label')%||%'',ignore.case=TRUE))z[]<-NA}
  if(v=='v438')z[!is.na(z)&(z<1000|z>2200)]<-NA_real_;if(v=='v445')z[!is.na(z)&(z<1200|z>6000)]<-NA_real_;o[[v]]<-z
 };o[,row:=NULL];o
}

MATV<-c('v106','v133','v155','v714','v717','v501','v130','v131','v438','v445','v457','v190','v191','v201','v212','v701','v705','v715','v730','v157','v158','v159','v481','v467b','v467c','v467d','v467f','v743a','v743b','v743d','v739','v745a','v745b','v104','v105','v025','v605','v613')

design_fields <- function(d,y,p='v') {
 cluster<-getn(d,paste0(p,'021'));cluster[is.na(cluster)]<-getn(d,paste0(p,'001'))[is.na(cluster)]
 st<-getn(d,paste0(p,'022'));if(length(unique(na.omit(st)))<2){st<-getn(d,paste0(p,'024'))*10+getn(d,paste0(p,'025'));log_msg('Documented legacy stratum reconstruction for ',y,' ',p)}
 data.table(year=y,wt=getn(d,paste0(p,'005'))/1e6,psu=key(y,cluster),strata=key(y,st),hh=key(y,getn(d,paste0(p,'001')),getn(d,paste0(p,'002'))),state=state_name(getlab(d,if(p=='hv')'shstate' else 'sstate')),zone=tools::toTitleCase(tolower(getlab(d,paste0(p,'024')))))
}

make_birth <- function(y) {
 d<-raw(y,'BR');d[,mother:=key(y,d$caseid)];ir<-raw(y,'IR');ir[,mother:=key(y,ir$caseid)];extra<-setdiff(MATV,names(d));d<-join_safe(d,ir[,c('mother',intersect(extra,names(ir))),with=FALSE],'mother','BR maternal context');o<-cbind(design_fields(d,y),features(d,c(MATV,'b4','b0','bord','b11')))
 o[,`:=`(mother=key(y,d$caseid),bidx=getn(d,'bidx'),birth_cmc=getn(d,'b3'),interview_cmc=getn(d,'v008'),age_month=getn(d,'v008')-getn(d,'b3'),maternal_birth_age=(getn(d,'b3')-getn(d,'v011'))/12,birth_month=(getn(d,'b3')-1)%%12+1,birth_year=floor((getn(d,'b3')-1)/12)+1900,first_birth=getn(d,'bord')==1,alive=getn(d,'b5')==1,b6=getn(d,'b6'),b7=getn(d,'b7'))]
 o[,id:=key(mother,bidx)];o[,day_death:=ifelse(b6>=100&b6<=130,b6-100,NA_real_)]
 o[,neonatal:=ifelse(alive,0L,ifelse(!is.na(day_death),as.integer(day_death<28),ifelse(b6>=201&b6<=398&!b6%in%c(299,399),0L,NA_integer_)))];o[,postneo:=ifelse(alive,0L,ifelse(!is.na(day_death),as.integer(day_death>=28),ifelse(b6>=201&b6<=211,1L,ifelse((b6>=212&b6<=298)|(b6>=301&b6<=398),0L,NA_integer_))))]
 o[,age_days:=getn(d,'v008a')-getn(d,'b18')];o[is.na(age_days),age_days:=age_month*30.4375]
 # Interval-censored prior death is counted only when its upper bound precedes the index birth.
 o[,death_cmc_upper:=ifelse(!is.na(day_death),birth_cmc+2,ifelse(b6>=201&b6<299,birth_cmc+(b6-200)+1,ifelse(b6>=301&b6<399,birth_cmc+12*(b6-300)+12,Inf)))]
 setorder(o,mother,birth_cmc,bidx);o[,prior_loss:=vapply(seq_len(.N),function(i)as.integer(any(!alive & death_cmc_upper<birth_cmc[i],na.rm=TRUE)),integer(1)),by=mother]
 o[,recent:=birth_cmc==max(birth_cmc,na.rm=TRUE),by=mother];assert_unique(o,'id','BR');o
}

facility_code <- function(x,year) {yes<-if(year==2024)c(21:27,31,32,35:38,41,42,46)else c(21,22,23,26,31,32,36);no<-if(year==2024)c(11,12,33,34,96)else c(11,12,96);ifelse(x%in%yes,1L,ifelse(x%in%no,0L,NA_integer_))}
