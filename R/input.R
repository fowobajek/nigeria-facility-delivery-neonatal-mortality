# Prepare only the BR, IR and KR inputs used by this study.
source_manifest <- function(root) {
  if (!nzchar(root) || !dir.exists(root)) stop('Set DHS_DATA_DIR to the directory containing the extracted SPSS recodes.')
  paths <- list.files(root, pattern='[.]sav$', full.names=TRUE, recursive=TRUE, ignore.case=TRUE)
  layout <- data.table(year=YEARS, release=c('53','6A','7B','8B'))
  manifest <- layout[, .(recode=c('BR','IR','KR')), by=.(year,release)]
  manifest[, name := paste0('NG',recode,release,'FL.SAV')]
  files <- toupper(basename(paths))
  for (name in manifest$name) {
    if (sum(files==name)!=1L) stop('Expected exactly one copy of ',name,' under DHS_DATA_DIR')
  }
  manifest[,path := paths[match(name,files)]]
  manifest
}

prepare_inputs <- function() {
  manifest <- source_manifest(Sys.getenv('DHS_DATA_DIR'))
  fields <- fread(file.path(BASE,'config','source_fields.csv'))
  for (i in seq_len(nrow(manifest))) {
    rc <- manifest$recode[i]
    path <- manifest$path[i]
    names_in_file <- names(haven::read_sav(path,n_max=0))
    wanted <- fields[recode==rc,pattern]
    selected <- unique(unlist(lapply(wanted,function(pattern) {
      names_in_file[grepl(glob2rx(pattern),tolower(names_in_file))]
    })))
    rows <- as.data.table(haven::read_sav(path,col_select=tidyselect::all_of(selected)))
    setnames(rows,tolower(names(rows)))
    target <- file.path(BASE,'cache',sprintf('raw_%d_%s.rds',manifest$year[i],rc))
    sap7_write_rds(rows,target)
    rm(rows)
  }
  ensure_sap7_birth_cache()
  births <- sap7_prepare_inputs(report=TRUE)$primary
  observed <- births[, .(births=.N,deaths=sum(y)), by=year][order(year)]
  print(observed)
  if (!identical(observed$births,c(11100L,12305L,12317L,10205L)) ||
      !all(observed$deaths==c(363L,405L,398L,334L))) stop('Cohort counts differ from the study. Check survey release and input selection.')
}

load_boundaries <- function(path=Sys.getenv('DHS_BOUNDARY_DIR')) {
  if (!nzchar(path)) return(list())
  if (!dir.exists(path)) stop('DHS_BOUNDARY_DIR does not exist')
  files <- list.files(normalizePath(path),pattern='[.]zip$',ignore.case=TRUE,full.names=TRUE)
  out <- list()
  for (year in YEARS) {
    archive <- files[startsWith(basename(files),paste('Nigeria',year,'DHS'))]
    if (length(archive)!=1L) stop('Expected one Nigeria ',year,' DHS boundary archive')
    members <- unzip(archive,list=TRUE)$Name
    layers <- members[grepl('[.]shp$',members,ignore.case=TRUE)]
    if (!length(layers)) stop('No shapefile layer in ',basename(archive))
    shapes <- do.call(rbind,lapply(layers,function(layer) sf::st_read(paste0('/vsizip/',archive,'/',layer),quiet=TRUE)))
    shapes <- sf::st_make_valid(shapes)
    shapes$state <- state_name(shapes$REGNAME)
    out[[as.character(year)]] <- shapes
  }
  out
}
