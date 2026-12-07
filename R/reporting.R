html_escape <- function(x) {x<-gsub('&','&amp;',as.character(x),fixed=TRUE);x<-gsub('<','&lt;',x,fixed=TRUE);gsub('>','&gt;',x,fixed=TRUE)}

publication_table <- function(d,sap,name,title,note='') {
 write_csv(d,file.path(OUT,sap,paste0(name,'.csv')));x<-copy(as.data.table(d));for(v in names(x))if(is.numeric(x[[v]]))x[,(v):=ifelse(is.na(get(v)),'—',formatC(get(v),format='fg',digits=4))]
 h<-paste0('<!doctype html><meta charset="utf-8"><style>body{font:14px Georgia;margin:40px;max-width:1300px}table{border-collapse:collapse;width:100%;font-size:12px}th,td{padding:7px;text-align:left;vertical-align:top}th{border-top:2px solid;border-bottom:1px solid}tr:last-child td{border-bottom:2px solid}caption{text-align:left;font-weight:bold;padding:12px 0}.note{font-size:12px}</style><h1>',html_escape(title),'</h1>',if(PROFILE=='integration')'<p><b>INTEGRATION RUN — NOT FINAL INFERENCE</b></p>'else'',knitr::kable(x,format='html',escape=TRUE),'<p class="note">',html_escape(note),'</p>')
 writeLines(h,file.path(OUT,sap,paste0(name,'.html')))
 writeLines(as.character(knitr::kable(x,format='latex',booktabs=TRUE,escape=TRUE,caption=title)),file.path(OUT,sap,paste0(name,'.tex')))
}

cohort_table <- function(d,sap) {
 a<-d[,.(children=.N,events=sum(y),PSUs=uniqueN(psu),states=uniqueN(na.omit(state)),effective_n=neff(wt),weighted_percent=100*wm(y,wt)),by=year]
 publication_table(a,sap,'Table_1_cohort','Analytic cohort by survey round','Effective n is the Kish weight-only effective sample size; it does not include design effects from clustering. Counts are unweighted; proportions are survey weighted.')
}

flow_figure <- function(sap) {
 p<-file.path(OUT,sap,'cohort_flow.csv');if(!file.exists(p))return(invisible(NULL));d<-fread(p);if(!nrow(d))return(invisible(NULL))
 dq<-function(x)paste0('"',gsub('\n','\\n',gsub('"','\\"',x,fixed=TRUE),fixed=TRUE),'"')
 labs<-vapply(seq_len(nrow(d)),function(i)paste(c(strwrap(gsub(' \u2013 ',' - ',sub(' (parallel branch)','',d$stage[i],fixed=TRUE)),width=48),paste0('n = ',format(d$n[i],big.mark=','),' | PSUs = ',d$psus[i])),collapse='\n'),character(1))
 edges<-if(nrow(d)>1)paste0('n',seq_len(nrow(d)-1),' -> n',2:nrow(d),';')else character()
 dev<-which(grepl('Development',d$stage));test<-which(grepl('Held-out',d$stage));if(length(dev)==1&&length(test)==1&&dev>1){edges<-edges[!grepl(paste0('^n',dev,' -> n',test),edges)];edges<-c(edges,paste0('n',dev-1,' -> n',test,';'),paste0('{rank=same; n',dev,'; n',test,';}'))}
 lines<-c('digraph G {','graph [rankdir=TB, bgcolor="white", pad="0.25", nodesep="0.4", ranksep="0.45", fontname="Helvetica", fontsize=11];','node [shape=box,style="rounded,filled",fillcolor="#E6F1F6",fontname="Helvetica",fontsize=11,margin="0.15,0.12"];','edge [color="#444444",arrowsize=0.65];',paste0('n',seq_along(labs),' [label=',vapply(labs,dq,character(1)),'];'),edges,'}')
 path<-file.path(OUT,sap,'Figure_cohort_flow.dot');writeLines(lines,path);dot<-Sys.which('dot');if(!nzchar(dot)&&file.exists('/opt/homebrew/bin/dot'))dot<-'/opt/homebrew/bin/dot';if(!nzchar(dot))stop('Graphviz dot is required to render cohort diagrams.');for(ext in c('pdf','png','svg'))stopifnot(system2(dot,c(paste0('-T',ext),'-Gdpi=600',shQuote(path),'-o',shQuote(file.path(OUT,sap,paste0('Figure_cohort_flow.',ext)))))==0)
}

missing_table <- function(d,vars,sap) {
 z<-rbindlist(lapply(intersect(vars,names(d)),function(v)d[,.(variable=v,n=.N,missing=sum(is.na(get(v))),percent_missing=100*mean(is.na(get(v)))),by=year]));write_csv(z,file.path(OUT,sap,'covariate_missingness.csv'))
}

mark_status <- function(sap,status,detail) {write_csv(data.table(study=sap,profile=PROFILE,status=status,detail=detail,time=as.character(Sys.time())),file.path(OUT,sap,'status.csv'))}

start_sap <- function(sap) {p<-file.path(OUT,sap,'cohort_flow.csv');if(file.exists(p))unlink(p);mark_status(sap,'running','See run log for current stage')}

finish_sap <- function(sap,detail='Primary model and aggregate outputs executed; see scope register for secondary modules.',analysis_status=NULL) {
 report_error<-tryCatch({flow_figure(sap);NULL},error=function(e)conditionMessage(e))
 status<-if(!is.null(analysis_status))analysis_status else if(PROFILE=='full')'executed_pending_scientific_review'else'integration_only'
 write_csv(data.table(artifact='cohort_flow',rendered=is.null(report_error),
                      error=if(is.null(report_error))NA_character_ else report_error),
           file.path(OUT,sap,'reporting_status.csv'))
 if(!is.null(report_error)) {
  if(PROFILE=='full'&&is.null(analysis_status))status<-'executed_reporting_incomplete'
  detail<-paste(detail,'Cohort diagram rendering failed:',report_error,
                'Statistical outputs are retained; previous rendered cohort diagrams may be stale.')
  log_msg(sap,' reporting warning: ',report_error)
 }
 mark_status(sap,status,detail)
}
