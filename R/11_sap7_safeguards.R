# Rerun safeguards only; sourcing this file does not fit models or change data.
sap7_hash <- function(object) {
 path <- tempfile(fileext='.rds')
 on.exit(unlink(path), add=TRUE)
 saveRDS(object,path,version=2,compress=FALSE)
 unname(tools::md5sum(path))
}

sap7_function_spec <- function(name) {
 f <- get(name,mode='function',inherits=TRUE)
 # Deparse excludes source-reference environments and console width settings.
 list(formals=paste(deparse(formals(f),width.cutoff=500L),collapse='\n'),
      body=paste(deparse(body(f),width.cutoff=500L),collapse='\n'))
}

sap7_replace_file <- function(tmp,path) {
 # POSIX rename replaces atomically. Windows needs the old file moved first.
 backup <- NULL
 if(.Platform$OS.type=='windows' && file.exists(path)) {
  backup <- tempfile(pattern='previous_',tmpdir=dirname(path))
  if(!file.rename(path,backup))stop('Cannot move existing file for replacement: ',path)
 }
 if(!file.rename(tmp,path)) {
  if(!is.null(backup))file.rename(backup,path)
  stop('Cannot save file: ',path)
 }
 if(!is.null(backup))unlink(backup)
 invisible(path)
}

sap7_write_rds <- function(object,path) {
 tmp <- tempfile(pattern='pending_',tmpdir=dirname(path))
 on.exit(unlink(tmp),add=TRUE)
 saveRDS(object,tmp,version=2,compress=FALSE)
 sap7_replace_file(tmp,path)
}

sap7_require_columns <- function(d,vars,label,require_observed=FALSE) {
 missing <- setdiff(vars,names(d))
 if(length(missing))stop(label,' is missing required columns: ',paste(missing,collapse=', '),
                         '. Rebuild the data cache; predictors must not be silently dropped.')
 if(require_observed) {
  absent <- vars[vapply(vars,function(v)all(is.na(d[[v]])),logical(1))]
  if(length(absent))stop(label,' has entirely missing required fields: ',paste(absent,collapse=', '))
 }
 invisible(TRUE)
}

ensure_sap7_birth_cache <- function() {
 # An old cache can contain some of the right columns yet predate the IR join.
 # Validate provenance; rebuild unverified caches from the raw BR/IR records.
 path <- file.path(BASE,'cache','births.rds')
 meta <- file.path(BASE,'cache','births.provenance.rds')
 sources <- file.path(BASE,'cache',as.vector(outer(YEARS,c('BR','IR'),
                  function(y,r)paste0('raw_',y,'_',r,'.rds'))))
 if(any(!file.exists(sources)))stop('Missing raw BR/IR caches. Run build_data() before SAP7.')
 source_hash <- tools::md5sum(sources)
 names(source_hash) <- basename(sources)
 code <- c('make_birth','features','clean_feature','design_fields','join_safe','assert_unique','raw','getn','getlab','key','state_name','num')
 spec <- sap7_hash(list(version=1L,years=YEARS,MATV=MATV,numeric_features=numeric_features,
                       sources=source_hash,code=lapply(code,sap7_function_spec)))
 old <- if(file.exists(meta))tryCatch(readRDS(meta),error=function(e)NULL)else NULL
 verified <- file.exists(path) && is.list(old) && identical(old$spec,spec) &&
             identical(old$cache_hash,unname(tools::md5sum(path)))
 if(!verified) {
  log_msg('sap7 rebuilding unverified birth cache from BR and linked maternal IR data')
  fresh <- rbindlist(lapply(YEARS,make_birth),fill=TRUE)
  sap7_require_columns(fresh,unique(c('id','year','wt','psu','strata','neonatal','recent','age_days',
                                     'age_month',setdiff(CAUSAL_X,'m10'))),'Rebuilt birth cache')
  sap7_require_columns(fresh[year%in%c(2008,2013,2018,2024)],
                       c('v106','v190','v025','v438'),'Linked maternal context',TRUE)
  assert_unique(fresh,'id','rebuilt BR')
  sap7_write_rds(fresh,path)
  sap7_write_rds(list(spec=spec,cache_hash=unname(tools::md5sum(path))),meta)
 }
 if(exists('DHS_PSU_FRAME',envir=.GlobalEnv,inherits=FALSE))rm('DHS_PSU_FRAME',envir=.GlobalEnv)
 invisible(path)
}

sap7_acquire_lock <- function() {
 path <- file.path(OUT,'sap7','sap7_run.lock')
 busy <- function(msg)stop(structure(list(message=paste('SAP7 lock:',msg,path),call=NULL),
                                    class=c('sap7_lock_busy','error','condition')))
 # Serialise ownership checks and replacement, including when two restarts arrive together.
 guard <- filelock::lock(paste0(path,'.guard'),timeout=0)
 if(is.null(guard))busy('another process is updating')
 on.exit(filelock::unlock(guard),add=TRUE)
 if(dir.exists(path)){
  owner_path<-file.path(path,'owner.txt')
  owner<-if(file.exists(owner_path))readLines(owner_path,warn=FALSE)else character()
  pid<-sub('^PID: ','',grep('^PID: [1-9][0-9]*$',owner,value=TRUE))
  host<-sub('^Host: ','',grep('^Host: ',owner,value=TRUE))
  if(length(pid)!=1L||!identical(host,unname(Sys.info()[['nodename']]))||!file.exists('/bin/ps'))
   busy('owner cannot be verified on this host')
  status<-suppressWarnings(system2('/bin/ps',c('-p',pid,'-o','pid='),stdout=TRUE,stderr=TRUE))
  if(!identical(attr(status,'status'),1L)||length(status))busy('owner is active or its status cannot be verified')
  if(!identical(owner,readLines(owner_path,warn=FALSE)))busy('owner changed during check')
  dest<-tempfile('sap7_stale_lock_',tmpdir=dirname(path))
  if(!file.rename(path,dest))busy('could not archive stale ownership record')
  log_msg('sap7 archived stale local lock for PID ',pid,' at ',dest)
 }
 if(!dir.create(path,showWarnings=FALSE))busy('could not acquire')
 tryCatch(writeLines(c(paste('PID:',Sys.getpid()),paste('Host:',Sys.info()[['nodename']]),
                      paste('Started:',format(Sys.time(),tz='UTC',usetz=TRUE))),file.path(path,'owner.txt')),
          error=function(e){unlink(path,recursive=TRUE);stop(e)})
 path
}

sap7_checkpoint_signature <- function(d,cfg) {
 fields <- unique(c('id','year','psu','strata','wt','facility','y',CAUSAL_X))
 # Preserve row order: fold generation depends on the order of unique PSUs.
 values <- setNames(lapply(fields,function(v)d[[v]]),fields)
 methods <- c('causal_crossfit','fit_ensemble','pred_ensemble','incremental','weighted_logloss',
              'fit_fast_tree','pred_fast_tree','fit_spline_logistic','pred_spline_logistic',
              'fit_prep','bake','folds','sap7_multipliers','weights_round','wm','clamp')
 frame <- sap7_design_frame()[year%in%unique(d$year),.(year,psu,strata)]
 versions <- vapply(c('data.table','xgboost','glmnet','Matrix','splines'),
                    function(p)as.character(utils::packageVersion(p)),character(1))
 sap7_hash(list(version=1L,profile=PROFILE,seed=SEED,B=B_CAUSAL,delta=2,
                vars=CAUSAL_X,config=cfg,data=values,frame=as.data.frame(frame),
                methods=lapply(methods,sap7_function_spec),
                packages=versions,R=as.character(getRversion())))
}

sap7_empty_checkpoint <- function()data.table(replicate=integer(),estimate=numeric(),error=character())

sap7_validate_checkpoint <- function(x,B) {
 if(!all(c('replicate','estimate')%in%names(x)))stop('Missing bootstrap checkpoint columns')
 if(!is.numeric(x$replicate)||anyNA(x$replicate)||
    any(!is.finite(x$replicate)|x$replicate!=floor(x$replicate)|x$replicate<1|x$replicate>B))
  stop('Invalid or out-of-range bootstrap replicate IDs')
 if(anyDuplicated(x$replicate))stop('Duplicate bootstrap replicate IDs')
 if(!is.numeric(x$estimate))stop('Bootstrap estimates must be numeric')
 if(!'error'%in%names(x))x[,error:=NA_character_]
 x[,.(replicate=as.integer(replicate),estimate,error=as.character(error))]
}

sap7_write_checkpoint <- function(x,path,B) {
 x <- sap7_validate_checkpoint(copy(x),B)
 setorder(x,replicate)
 tmp <- tempfile(pattern='bootstrap_',tmpdir=dirname(path))
 on.exit(unlink(tmp),add=TRUE)
 fwrite(x,tmp,na='NA')
 sap7_replace_file(tmp,path)
 invisible(x)
}

sap7_prepare_checkpoint <- function(path,signature,B) {
 stamp <- paste0(path,'.signature')
 recorded <- if(file.exists(stamp))tryCatch(readLines(stamp,warn=FALSE),error=function(e)character())else character()
 old <- sap7_empty_checkpoint()
 reason <- NULL
 if(file.exists(path)||file.exists(stamp)) {
  if(!identical(recorded,signature))reason <- 'missing or different specification signature'
  else if(file.exists(path)) {
   old <- tryCatch(sap7_validate_checkpoint(fread(path,na.strings='NA',
                        colClasses=c(replicate='numeric',estimate='numeric')),B),error=function(e)e)
   if(inherits(old,'error'))reason <- conditionMessage(old)
  }
 }
 if(!is.null(reason)) {
  root <- file.path(BASE,'output','superseded',PROFILE,'sap7')
  if(!dir.exists(root)&&!dir.create(root,recursive=TRUE))stop('Cannot create SAP7 archive')
  archive <- tempfile(pattern='bootstrap_',tmpdir=root)
  if(!dir.create(archive))stop('Cannot create SAP7 checkpoint archive')
  files <- c(path,stamp,file.path(dirname(path),paste0('Table_primary_contrast.',c('csv','html','tex'))))
  for(f in files[file.exists(files)])if(!file.rename(f,file.path(archive,basename(f))))
   stop('Could not archive SAP7 artifact: ',f)
  log_msg('sap7 archived checkpoint (',reason,') to ',archive)
  old <- sap7_empty_checkpoint()
 }
 # Failed rows remain available for diagnostics until replaced by a retry.
 if(any(!is.finite(old$estimate))) {
  log_msg('sap7 will retry ',sum(!is.finite(old$estimate)),' failed bootstrap replicates')
 }
 tmp <- tempfile(pattern='signature_',tmpdir=dirname(stamp))
 on.exit(unlink(tmp),add=TRUE)
 writeLines(signature,tmp)
 sap7_replace_file(tmp,stamp)
 old
}

sap7_merge_checkpoint <- function(old,new,B) {
 new <- sap7_validate_checkpoint(copy(new),B)
 sap7_validate_checkpoint(rbindlist(list(old[!replicate%in%new$replicate],new),use.names=TRUE),B)
}

sap7_retry_ids <- function(checkpoint,B) {
 setdiff(seq_len(B),checkpoint[is.finite(estimate),replicate])
}

# Scope the legacy-checkpoint migration to the reviewed source revision.
sap7_compatible_review_revision <- function(hash) identical(hash,'6deec387db775be8d65cfe5086925d1e')
