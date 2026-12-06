#%% GenomicSEM / cross-trait LDSC: 15 traits, direct from original data/<TRAIT>/*.gz
# Raw-file choices/aliases follow data_preprocessing_updated_local_chain.py.
# FIX: whitespace-delimited GWAS (e.g. ADHD2022) use explicit space separators
# rather than fread(sep=''), and Nca/Nco supply variant-level effective N.
# ALZ2022 and ADRD2026 are GRCh38; all other traits are treated as GRCh37.
# Requires GenomicSEM, data.table, R.utils and the EUR LDSC/HapMap3 reference files.
# rtracklayer/GenomicRanges/IRanges + UCSC chain are needed to rescue GRCh38
# variants without usable rsIDs. Python PathGPS outputs are NOT used.

library(devtools)
# install_github("GenomicSEM/GenomicSEM")   # only if needed
library(pacman)
pacman::p_load(arrow, data.table, rstudioapi, GFA, softImpute, readxl, ggplot, ggsave) 
library(Matrix) 
install.packages("BiocManager")
BiocManager::install(c("rtracklayer", "GenomicRanges", "IRanges"))
setwd(dirname(getActiveDocumentContext()$path))
suppressPackageStartupMessages({
  library(GenomicSEM)
  library(data.table)
})
if (!requireNamespace('R.utils', quietly=TRUE)) stop('Install R.utils for compressed GWAS input: install.packages("R.utils")')

#%% 0. Working paths / controls
script_args <- grep('^--file=', commandArgs(FALSE), value=TRUE)
if (length(script_args)) {
  script_dir <- dirname(normalizePath(sub('^--file=', '', script_args[1]), mustWork=TRUE))
} else if (requireNamespace('rstudioapi', quietly=TRUE) && rstudioapi::isAvailable() &&
           nzchar(rstudioapi::getSourceEditorContext()$path)) {
  script_dir <- dirname(normalizePath(rstudioapi::getSourceEditorContext()$path))
} else script_dir <- getwd()
setwd(script_dir)
pick_dir <- function(env, candidates) {
  override <- Sys.getenv(env, unset='')
  if (nzchar(override)) {
    if (!dir.exists(override)) stop(env, ' not found: ', override)
    return(normalizePath(override))
  }
  choices <- candidates[dir.exists(candidates)]
  if (!length(choices)) stop('Missing directory for ', env, '. Checked: ', paste(candidates, collapse='; '))
  normalizePath(choices[1])
}


data_root <- pick_dir('DATA_ROOT', c(file.path(script_dir, '..', '..', 'data')))
ld <- pick_dir('LD_DIR', c(file.path(script_dir, 'eur_w_ld_chr'), file.path(script_dir, '..', 'eur_w_ld_chr'), file.path(dirname(data_root), 'eur_w_ld_chr')))
wld <- ld
hm3 <- Sys.getenv('HM3_FILE', unset=file.path(ld, 'w_hm3.snplist'))
if (!file.exists(hm3)) stop('Missing HapMap3 allele reference: ', hm3, '. Set HM3_FILE to your w_hm3.snplist path.')
for (i in 1:22) if (!file.exists(file.path(ld, sprintf('%d.l2.ldscore.gz', i))))
  stop('Missing chromosome LD scores: ', file.path(ld, sprintf('%d.l2.ldscore.gz', i)))
prepared_dir <- file.path(script_dir, 'genomicsem_prepared')
munged_dir <- file.path(script_dir, 'munged')
output_dir <- file.path(script_dir, 'LDSC_results')
for (d in c(prepared_dir, munged_dir, output_dir)) dir.create(d, recursive=TRUE, showWarnings=FALSE)
RUN_MUNGE <- TRUE              # FALSE = use existing munged/*.sumstats.gz
SKIP_COMPLETED <- TRUE         # TRUE = resume without remunging successful traits
KEEP_PREPARED <- FALSE        # TRUE = retain intermediate full HM3 tab-delimited files
ALLOW_APPROXIMATE_N <- TRUE   # exploratory only: use coarse N when verified Neff missing
INFO_FILTER <- 0.9
MAF_FILTER <- 0.01
QAP_PERM <- 10000L
LIFT_BATCH <- 200000L

#%% 1. Exact releases, directories and file disambiguation from Python loader
config <- data.table(
  trait=c('ADHD','ADRD','ALS','ALZ','AN','ASD','BIP','EA',
          'MDD','NEURO','OCD','OCS','PANIC','PTSD','SCZ'),
  stem=c('adhd2022','adrd2026','als2021','alz2022','an2019','asd2019','bip2024','ea2022',
         'mdd2025','neuro2018','ocd2025','ocs2024','panic2019','ptsd2024','scz2022'),
  folder=c('ADHD2022','ADRD2026','ALS2021','ALZ2022','AN2019','ASD2019','BIP2024','EA2022',
           'MDD2025','NEURO2018','OCD2025','OCS2024','PANIC2019','PTSD2024','SCZ2022'),
  hint=c(NA,'GCST90704647','GCST90027164',NA,NA,NA,'eur_no23andme',NA,'pgc-mdd2025_EHR_eur',
         NA,'daner_OCD_full_wo23andMe_190522',NA,NA,'eur_ptsd_pcs_v4_aug3_2021',
         'wave3_european_autosome'),
  build=c('GRCh37','GRCh38','GRCh37','GRCh38','GRCh37','GRCh37','GRCh37',
          'GRCh37','GRCh37','GRCh37','GRCh37','GRCh37','GRCh37','GRCh37','GRCh37'),
  kind=c('binary','binary','binary','binary','binary','binary','binary',
         'quantitative','binary','quantitative','binary','quantitative','binary',
         'binary','binary'),
  N_fallback=c(128214,260093,87381,382472,52042,44367,191722,
               765283,980900,390278,92032,33943,7018,641533,126282),
  N_status=c('crude case-control Neff','provisional no-proxy estimate',
             'crude case-control Neff',
             'provisional published estimate','crude case-control Neff',
             'crude case-control Neff',
             'approximate for EUR no23andMe','published no-23andMe quantitative N',
             'approximate EHR EUR subgroup',
             'published no-23andMe quantitative N','crude case-control Neff',
             'published quantitative N',
             'crude case-control Neff','published European effective N',
             'provisional European case-control Neff')
)

trait.names <- config$trait
stopifnot(nrow(config)==15L, uniqueN(config$trait)==15L)
find_raw <- function(cf) {
  folder <- file.path(data_root, cf$folder)
  if (!dir.exists(folder)) stop(cf$trait, ': raw-data folder absent: ', folder)
  paths <- list.files(folder, pattern='\\.(gz|bgz)$', recursive=TRUE, full.names=TRUE, ignore.case=TRUE)
  paths <- paths[!grepl('\\.tar\\.gz$', paths, ignore.case=TRUE)]
  if (!length(paths)) stop(cf$trait, ': no gz/bgz GWAS file in ', folder)
  if (!is.na(cf$hint)) {
    norm <- function(x) gsub('[^a-z0-9]', '', tolower(x))
    selected <- paths[grepl(norm(cf$hint), norm(basename(paths)), fixed=TRUE)]
    if (length(selected)==1L) return(selected)
    if (length(selected)>1L) stop(cf$trait, ': multiple raw files match hint: ', paste(selected,collapse='; '))
  }
  if (length(paths)==1L) return(paths)
  stop(cf$trait, ': multiple compressed files; specify/adjust config$hint. Candidates: ',paste(paths,collapse='; '))
}

#%% 2. HM3 allele reference and GRCh37 position-to-rsID index
hm3_ref <- fread(hm3, showProgress=FALSE)
setnames(hm3_ref, toupper(names(hm3_ref)))
if (!all(c('SNP','A1','A2') %in% names(hm3_ref))) stop('HM3 reference must have SNP, A1, A2 columns: ',hm3)
hm3_ref <- unique(hm3_ref[, .(SNP=as.character(SNP), REF_A1=toupper(A1), REF_A2=toupper(A2))], by='SNP')
setkey(hm3_ref, SNP)
cat('Loaded ', nrow(hm3_ref), ' HM3 reference variants\n', sep='')
# The EUR LD-score reference includes rsIDs and GRCh37 CHR/BP positions.
# It permits coordinate-only raw variants to be matched without any PathGPS intermediates.
load_pos_ref <- function() {
  chunks <- lapply(1:22, function(i) {
    f <- file.path(ld, sprintf('%d.l2.ldscore.gz', i))
    z <- fread(f, select=c('CHR','SNP','BP'), showProgress=FALSE)
    z[, .(CHR=as.integer(CHR), BP=as.integer(BP), SNP=as.character(SNP))]
  })
  pos <- rbindlist(chunks)
  pos <- pos[SNP %chin% hm3_ref$SNP & is.finite(BP) & CHR %in% 1:22]
  pos <- unique(pos)
  # Only position mappings yielding exactly one SNP are safe.
  pos <- pos[, if (uniqueN(SNP)==1L) .(SNP=SNP[1L]) else NULL, by=.(CHR,BP)]
  setkey(pos, CHR, BP)
  cat('Unique GRCh37 LD-reference positions: ',nrow(pos),'\n',sep='')
  pos
}
pos_ref <- NULL

#%% 3. Read raw data: metadata preheaders, GWAS-VCF, aliases and signed effects
norm_col <- function(x) gsub('[^a-z0-9]', '', tolower(sub('^#','',x)))
aliases <- list(
  CHR=c('chr','chrom','chromosome','chromosome_name','#chrom'),
  BP=c('bp','pos','position','base_pair_location','basepairlocation'),
  SNP=c('snp','rsid','rs_id','variant_id','variantid','markername','id'),
  BETA=c('beta','b','effect','effect_size','effectsize','es','log_odds','logodds'),
  SE=c('se','stderr','standard_error','standarderror','beta_se','log_odds_se','logoddsse'),
  P=c('p','pval','pvalue','p_value','p-value'),
  LOGP=c('lp','mlogp','neglog10p','minuslog10p','log10p','minus_log10_p'),
  OR=c('or','odds_ratio','oddsratio'),
  A1=c('a1','allele1','effect_allele','effectallele','ea','tested_allele','testedallele'),
  A2=c('a2','allele2','other_allele','otherallele','nea','non_effect_allele','noneffectallele'),
  Z=c('z','zscore','z_score','ez','zstat','z_stat'),
  FREQ=c('freq','freq1','eaf','af','maf','effect_allele_frequency','effectallelefrequency','fcon'),
  NEFF=c('neff','n_eff','effectiven','effective_sample_size','effectivesamplesize'),
  N=c('n','n_total','total_n','samplesize','sample_size'),
  NCASE=c('ncase','n_cases','cases','ncas','n_cas','nca'),
  NCONTROL=c('ncontrol','n_controls','controls','ncon','n_con','nco'),
  INFO_SCORE=c('imputation_info','imputationinfo','info_score','infoscore','info')
)
aliases <- lapply(aliases, norm_col)
first_col <- function(d, key) {
  cn <- norm_col(names(d)); ix <- match(aliases[[key]], cn, nomatch=0L)
  ix <- ix[ix>0L]
  if (length(ix)) d[[ix[1L]]] else NULL
}
to_num <- function(x) if (is.null(x)) NULL else suppressWarnings(as.numeric(gsub('^<','',as.character(x))))
header_spec <- function(path) {
  con <- gzfile(path, open='rt'); on.exit(close(con))
  lines <- readLines(con, n=300L, warn=FALSE)
  for (i in seq_along(lines)) {
    line <- lines[i]
    if (!nzchar(trimws(line)) || startsWith(line,'##')) next
    head <- sub('^#','',line)
    sep <- if (grepl('\t',head,fixed=TRUE)) '\t' else if (grepl(',',head,fixed=TRUE)) ',' else ''
    fields <- if (identical(sep,'')) strsplit(trimws(head),'\\s+')[[1L]] else strsplit(head,sep,fixed=TRUE)[[1L]]
    nms <- norm_col(fields)
    has <- function(key) any(nms %in% aliases[[key]])
    if ((has('CHR') && has('BP')) || (has('SNP') && any(vapply(c('BETA','SE','Z','OR','P','LOGP'),has,logical(1)))))
      return(list(skip=i-1L, sep=sep, cols=fields))
  }
  stop('Cannot detect GWAS header within first 300 lines of: ',path)
}
read_raw <- function(path, cf) {
  hs <- header_spec(path)
  norms <- norm_col(hs$cols)
  known <- unique(c(unlist(aliases, use.names=FALSE), c('ref','alt','format','info','qual','filter')))
  vcf <- all(c('format','ref','alt') %in% norms)
  selected <- which(norms %in% known)
  if (vcf) {
    fmt_idx <- match('format',norms)
    if (fmt_idx < length(norms)) selected <- unique(c(selected, fmt_idx+1L))
  }
  actual_sep <- if (identical(hs$sep,'')) ' ' else hs$sep
  cat('  header line ', hs$skip+1L,', separator ',if (actual_sep==' ') 'SPACE' else if (actual_sep=='\t') 'TAB' else actual_sep,
      ', reading ',length(selected),'/',length(norms),' columns\n',sep='')
  # BGZF (.bgz) may not be recognized as gzip by fread's extension detector.
  input <- if (grepl('\\.bgz$',path,ignore.case=TRUE))
    list(cmd=paste('gzip -dc',shQuote(path))) else list(file=path)
  raw <- do.call(data.table::fread,c(input,list(skip=hs$skip,sep=actual_sep,select=selected,
                                                showProgress=FALSE,na.strings=c('NA','.', ''),quote='')))
  if (ncol(raw)!=length(selected)) stop(cf$trait, ': parsed ',ncol(raw),' columns but expected ',length(selected),
                                        '. Inspect delimiter/header of: ',path)
  setnames(raw, sub('^#','',trimws(names(raw))))
  if (vcf) {
    fmt_name <- names(raw)[match('format', norm_col(names(raw)))]
    original_names <- norm_col(hs$cols)
    sample_name <- hs$cols[match('format', original_names)+1L]
    sample_name <- sub('^#','',sample_name)
    if (sample_name %in% names(raw)) {
      fmts <- unique(as.character(raw[[fmt_name]])); fmts <- fmts[!is.na(fmts)]
      extracted <- list()
      for (f in fmts) {
        idx <- which(!is.na(raw[[fmt_name]]) & raw[[fmt_name]]==f)
        keys <- toupper(strsplit(f,':',fixed=TRUE)[[1L]])
        parts <- data.table::tstrsplit(as.character(raw[[sample_name]][idx]),':', fixed=TRUE, fill=NA_character_)
        for (key in intersect(keys,c('ES','SE','LP','AF','SS','EZ','NEFF','PVAL','BETA','OR'))) {
          if (is.null(extracted[[key]])) extracted[[key]] <- rep(NA_character_,nrow(raw))
          j <- match(key,keys)
          if (j<=length(parts)) extracted[[key]][idx] <- parts[[j]]
        }
      }
      for (key in names(extracted)) if (!(norm_col(key) %in% norm_col(names(raw)))) raw[[key]] <- extracted[[key]]
    }
  }
  n <- nrow(raw)
  get <- function(k) first_col(raw,k)
  s <- get('SNP')
  if (is.null(s)) s <- rep(NA_character_,n)
  s <- as.character(s)
  if (vcf && 'INFO' %in% names(raw)) {
    info_s <- as.character(raw[['INFO']])
    rs <- sub('.*(?:^|;)RSID=([^;]+).*','\\1',info_s,perl=TRUE)
    rs[!grepl('(?:^|;)RSID=',info_s,perl=TRUE)] <- NA_character_
    missing <- is.na(s) | s=='' | s=='.'
    s[missing] <- rs[missing]
  }
  a1 <- get('A1'); a2 <- get('A2')
  if (is.null(a1) && 'ALT' %in% names(raw)) a1 <- raw[['ALT']]
  if (is.null(a2) && 'REF' %in% names(raw)) a2 <- raw[['REF']]
  if (is.null(a1) || is.null(a2)) stop(cf$trait,': missing source effect/other alleles: ',paste(names(raw),collapse=', '))
  p <- to_num(get('P'))
  if (is.null(p)) {
    lp <- to_num(get('LOGP'))
    if (!is.null(lp)) p <- 10^(-lp)
  }
  if (is.null(p)) stop(cf$trait, ': neither P nor -log10(P) is available')
  beta <- to_num(get('BETA')); z <- to_num(get('Z'))
  if (is.null(beta)) {
    or <- to_num(get('OR'))
    if (!is.null(or)) beta <- ifelse(is.finite(or) & or>0,log(or), NA_real_)
  }
  if (is.null(beta) && is.null(z)) stop(cf$trait, ': neither signed BETA/OR nor Z available')
  if (is.null(beta)) beta <- rep(NA_real_,n)
  if (is.null(z)) z <- rep(NA_real_,n)
  eff <- fifelse(is.finite(beta) & beta!=0,beta,z)
  chr <- get('CHR'); bp <- get('BP')
  if (is.null(chr)) chr <- rep(NA_character_,n)
  if (is.null(bp)) bp <- rep(NA_character_,n)
  chr <- as.character(chr); bp <- as.character(bp)
  need <- is.na(chr) | is.na(bp) | chr=='' | bp==''
  if (any(need)) {
    v <- s[need]
    chr_guess <- sub(':.*$', '', v)
    bp_guess <- sub('^[^:]*:([^:]*).*$', '\\1', v)
    bp_guess[!grepl(':',v,fixed=TRUE)] <- NA_character_
    missing_chr <- is.na(chr[need]) | chr[need]==''
    missing_bp <- is.na(bp[need]) | bp[need]==''
    chr[which(need)[missing_chr]] <- chr_guess[missing_chr]
    bp[which(need)[missing_bp]] <- bp_guess[missing_bp]
  }
  chr <- sub('^chr','',chr,ignore.case=TRUE)
  chr <- suppressWarnings(as.integer(ifelse(toupper(chr)=='X','23',ifelse(toupper(chr)=='Y','24',chr))))
  bp <- suppressWarnings(as.integer(bp))
  eaf <- to_num(get('FREQ'))
  if (is.null(eaf)) eaf <- rep(NA_real_,n)
  eaf[!is.finite(eaf) | eaf<0 | eaf>1] <- NA_real_
  info <- to_num(get('INFO_SCORE'))
  if (is.null(info)) info <- rep(NA_real_,n)
  info[!is.finite(info) | info<0 | info>1] <- NA_real_
  neff <- to_num(get('NEFF')); nraw <- to_num(get('N'))
  cases <- to_num(get('NCASE')); controls <- to_num(get('NCONTROL'))
  if (is.null(neff) && !is.null(cases) && !is.null(controls))
    neff <- 4*cases*controls/(cases+controls)
  if (is.null(neff)) neff <- rep(NA_real_,n)
  if (is.null(nraw)) nraw <- rep(NA_real_,n)
  if (cf$kind=='binary') {
    nvec <- neff
    n_source <- if (any(is.finite(neff) & neff>100)) 'source effective N (NEFF or 4*Ncase*Ncontrol/Ntotal)' else 'fallback'
  } else {
    # VCF SS is a total sample size, never automatically effective N for binary traits.
    ss <- to_num(if ('SS' %in% names(raw)) raw[['SS']] else NULL)
    if (is.null(ss)) ss <- rep(NA_real_,n)
    nvec <- fifelse(is.finite(nraw) & nraw>100,nraw,fifelse(is.finite(ss) & ss>100,ss,neff))
    n_source <- if (any(is.finite(nvec) & nvec>100)) 'source per-SNP N/SS/NEFF' else 'fallback'
  }
  if (any(!is.finite(nvec) | nvec<=100)) {
    missing_n <- !is.finite(nvec) | nvec<=100
    if (!ALLOW_APPROXIMATE_N) stop(cf$trait,': missing usable per-SNP N/Neff for ',sum(missing_n),' variants')
    nvec[missing_n] <- cf$N_fallback
    if (n_source=='fallback') n_source <- paste0('EXPLORATORY: ',cf$N_status)
    else n_source <- paste0(n_source,' + EXPLORATORY fallback for ',sum(missing_n),' SNPs')
    warning(cf$trait, ': using approximate study-level N for ',sum(missing_n), ' variants',call.=FALSE)
  }
  rm(raw); gc(FALSE)
  out <- data.table(SNP=s, CHR=chr, BP=bp, A1=toupper(trimws(as.character(a1))),
                    A2=toupper(trimws(as.character(a2))), effect=eff, P=p, N=nvec,
                    INFO=info, MAF=pmin(eaf,1-eaf))
  list(data=out, n_source=n_source, input_rows=n)
}

#%% 4. GRCh38 position liftover for variants not identifiable by HM3 rsID
chain_path <- Sys.getenv('CHAIN_FILE',unset='')
if (!nzchar(chain_path)) {
  paths <- c(file.path(script_dir,'hg38ToHg19.over.chain.gz'),file.path(script_dir,'..','hg38ToHg19.over.chain.gz'),
             file.path(dirname(data_root),'hg38ToHg19.over.chain.gz'))
  found <- paths[file.exists(paths)]
  if (length(found)) chain_path <- found[1L] else chain_path <- paths[1L]
}
get_chain <- function() {
  if (!requireNamespace('rtracklayer',quietly=TRUE) || !requireNamespace('GenomicRanges',quietly=TRUE) ||
      !requireNamespace('IRanges',quietly=TRUE))
    stop('GRCh38 coordinate-only variants need Bioconductor rtracklayer, GenomicRanges, IRanges. Install via BiocManager::install(c("rtracklayer","GenomicRanges","IRanges")).')
  if (!file.exists(chain_path)) stop('Missing hg38->hg19 chain: ',chain_path,
                                     '. Download https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz or set CHAIN_FILE.')
  tryCatch(rtracklayer::import.chain(chain_path),error=function(e) {
    # Some rtracklayer builds require an uncompressed UCSC chain.
    decompressed <- file.path(prepared_dir,'hg38ToHg19.over.chain')
    if (!file.exists(decompressed)) R.utils::gunzip(chain_path,destname=decompressed,remove=FALSE,overwrite=TRUE)
    rtracklayer::import.chain(decompressed)
  })
}
chain_object <- NULL
lift_positions <- function(chr, bp) {
  valid <- which(!is.na(chr) & !is.na(bp) & chr %in% 1:22 & bp>0)
  ans_chr <- rep(NA_integer_,length(chr)); ans_bp <- rep(NA_integer_,length(bp))
  if (!length(valid)) return(list(chr=ans_chr,bp=ans_bp,mapped=0L))
  if (is.null(chain_object)) chain_object <<- get_chain()
  for (start in seq.int(1L,length(valid),by=LIFT_BATCH)) {
    idx <- valid[start:min(start+LIFT_BATCH-1L,length(valid))]
    gr <- GenomicRanges::GRanges(seqnames=paste0('chr',chr[idx]),ranges=IRanges::IRanges(start=bp[idx],width=1L))
    lifted <- rtracklayer::liftOver(gr,chain_object)
    lengths <- S4Vectors::elementNROWS(lifted)
    single <- which(lengths==1L)
    if (length(single)) {
      hit <- unlist(lifted[single],use.names=FALSE)
      chr2 <- as.character(GenomicRanges::seqnames(hit))
      bp2 <- GenomicRanges::start(hit)
      chr2 <- suppressWarnings(as.integer(sub('^chr','',chr2)))
      okay <- which(!is.na(chr2) & chr2 %in% 1:22 & is.finite(bp2))
      ans_chr[idx[single[okay]]] <- chr2[okay]
      ans_bp[idx[single[okay]]] <- bp2[okay]
    }
  }
  list(chr=ans_chr,bp=ans_bp,mapped=sum(!is.na(ans_bp)))
}

#%% 5. Prepare a trait: rsID/position matching and allele alignment to HM3
complement <- function(x) chartr('ACGT','TGCA',x)
prepare_one <- function(i, source_file) {
  cf <- config[i]
  cat(sprintf('\n[%02d/15] %s: %s\n',i,cf$trait,source_file))
  parsed <- read_raw(source_file,cf); d <- parsed$data
  n0 <- nrow(d)
  d <- d[is.finite(P) & P>=0 & P<=1 & is.finite(effect) & effect!=0 & is.finite(N) & N>100 &
           grepl('^[ACGT]$',A1) & grepl('^[ACGT]$',A2) & A1!=A2]
  d[P==0,P:=1e-300]
  d[, SNP_ID := ifelse(grepl('^rs[0-9]+($|[_:;])',SNP),sub('^(rs[0-9]+).*','\\1',SNP),NA_character_)]
  matched <- !is.na(d$SNP_ID) & d$SNP_ID %chin% hm3_ref$SNP
  d[matched,SNP:=SNP_ID]
  n_direct <- sum(matched)
  n_pos <- 0L; n_lift <- 0L
  others <- d[!matched & CHR %in% 1:22 & is.finite(BP) & BP>0]
  if (nrow(others)) {
    if (is.null(pos_ref)) pos_ref <<- load_pos_ref()
    if (cf$build=='GRCh38') {
      lifted <- lift_positions(others$CHR,others$BP)
      others[,`:=`(CHR=lifted$chr,BP=lifted$bp)]
      n_lift <- lifted$mapped
      others <- others[!is.na(CHR) & !is.na(BP)]
    }
    # Make GRCh37 positional assignments only where the LD reference is unambiguous.
    others <- merge(others,pos_ref,by=c('CHR','BP'),all=FALSE,sort=FALSE,suffixes=c('','.pos'))
    others[, SNP := SNP.pos]
    others[, SNP.pos:=NULL]
    n_pos <- nrow(others)
    d <- rbindlist(list(d[matched],others),fill=TRUE)
  } else d <- d[matched]
  d[,SNP_ID:=NULL]
  d <- d[SNP %chin% hm3_ref$SNP]
  # Remove all duplicate rsID rows, including multiallelic or conflicting mappings.
  duplicated_snp <- duplicated(d$SNP) | duplicated(d$SNP,fromLast=TRUE)
  n_dup <- sum(duplicated_snp)
  if (n_dup) d <- d[!duplicated_snp]
  d <- merge(d,hm3_ref,by='SNP',all=FALSE,sort=FALSE)
  a1 <- d$A1; a2 <- d$A2; r1 <- d$REF_A1; r2 <- d$REF_A2
  # A/T and C/G are strand-ambiguous without trustworthy frequency calibration.
  pal <- (a1=='A' & a2=='T') | (a1=='T' & a2=='A') |
    (a1=='C' & a2=='G') | (a1=='G' & a2=='C')
  same <- a1==r1 & a2==r2
  swap <- a1==r2 & a2==r1
  rc1 <- complement(a1); rc2 <- complement(a2)
  rc_same <- rc1==r1 & rc2==r2
  rc_swap <- rc1==r2 & rc2==r1
  good <- !is.na(pal) & !pal & !is.na(same) & !is.na(swap) & !is.na(rc_same) & !is.na(rc_swap) &
    (same | swap | rc_same | rc_swap)
  flip <- (swap & !same) | (rc_swap & !rc_same & !same)
  d <- d[good]
  d[flip[good],effect:=-effect]
  d[,`:=`(A1=REF_A1,A2=REF_A2)]
  out <- d[,.(SNP,A1,A2,effect,P,N,INFO,MAF)]
  # No invented INFO/MAF: columns absent/unusable in source are omitted entirely.
  if (!any(is.finite(out$INFO))) out[,INFO:=NULL]
  if (!any(is.finite(out$MAF))) out[,MAF:=NULL]
  if (nrow(out)<10000L) stop(cf$trait, ': only ',nrow(out),' SNPs retained. Check raw format, reference build, rsIDs and alleles.')
  out_path <- file.path(prepared_dir,paste0(cf$trait,'.txt'))
  fwrite(out,out_path,sep='\t',na='NA')
  cat('  raw ',format(parsed$input_rows,big.mark=','),'; QC ',format(n0,big.mark=','),
      '; rsID ',format(n_direct,big.mark=','),'; position ',format(n_pos,big.mark=','),
      '; lifted ',format(n_lift,big.mark=','),'; duplicate rows ',n_dup,
      '; aligned HM3 ',format(nrow(out),big.mark=','),'\n',sep='')
  cat('  sample N: ',parsed$n_source,'\n',sep='')
  list(path=out_path,provenance=data.table(trait=cf$trait,input_file=source_file,build=cf$build,
                                           input_rows=parsed$input_rows,passed_basic_qc=n0,rsid_matches=n_direct,position_matches=n_pos,
                                           lifted_positions=n_lift,duplicate_rows_dropped=n_dup,retained_rows=nrow(out),
                                           n_source=parsed$n_source,n_median=median(out$N),prepared_file=out_path))
}

#%% 6. One-at-a-time munge; resume and write provenance
traits_munged <- file.path(munged_dir,paste0(trait.names,'.sumstats.gz'))
if (RUN_MUNGE) {
  provenance_file <- file.path(output_dir,'sample_size_provenance.csv')
  prior_provenance <- if (file.exists(provenance_file)) fread(provenance_file,showProgress=FALSE) else NULL
  provenance <- vector('list',nrow(config))
  for (i in seq_len(nrow(config))) {
    dst <- traits_munged[i]; cf <- config[i]
    if (SKIP_COMPLETED && file.exists(dst) && file.info(dst)$size>0) {
      message('[',i,'/15] ',cf$trait,': existing munged file found; skipping')
      if (!is.null(prior_provenance) && cf$trait %in% prior_provenance$trait) {
        provenance[[i]] <- prior_provenance[trait==cf$trait][.N]
      } else {
        provenance[[i]] <- data.table(trait=cf$trait,input_file=NA_character_,build=cf$build,
                                      input_rows=NA_integer_,passed_basic_qc=NA_integer_,rsid_matches=NA_integer_,
                                      position_matches=NA_integer_,lifted_positions=NA_integer_,duplicate_rows_dropped=NA_integer_,
                                      retained_rows=NA_integer_,n_source='previously munged; provenance unavailable',
                                      n_median=NA_real_,prepared_file=NA_character_)
      }
      next
    }
    input <- find_raw(cf)
    prep <- prepare_one(i,input)
    munge(files=prep$path,hm3=hm3,trait.names=cf$trait,N=NA_real_,
          info.filter=INFO_FILTER,maf.filter=MAF_FILTER,
          log.name=file.path(output_dir,paste0('munge_',cf$trait)),parallel=FALSE,overwrite=TRUE)
    created <- paste0(cf$trait,'.sumstats.gz')
    if (!file.exists(created)) stop(cf$trait, ': GenomicSEM::munge did not create ',created,'; inspect log in ',output_dir)
    if (file.exists(dst)) unlink(dst)
    if (!file.rename(created,dst)) stop('Failed to move ',created,' to ',dst)
    provenance[[i]] <- prep$provenance
    fwrite(rbindlist(Filter(Negate(is.null),provenance),fill=TRUE),file.path(output_dir,'sample_size_provenance.csv'))
    if (!KEEP_PREPARED) unlink(prep$path)
    gc(FALSE)
  }
  fwrite(rbindlist(provenance,fill=TRUE),file.path(output_dir,'sample_size_provenance.csv'))
}
if (any(!file.exists(traits_munged))) stop('Missing munged files: ',paste(traits_munged[!file.exists(traits_munged)],collapse=', '))

#%% 7. Multivariable LDSC (all 15 traits)
# When N is effective case-control N, sample.prev=0.5 is recommended.
# population.prev=NA: genetic covariances are on the untransformed scale;
# importantly, r_g is invariant to positive trait-specific scale changes.
sample.prev <- ifelse(config$kind == 'binary', 0.5, NA_real_)
population.prev <- rep(NA_real_, nrow(config))
LDSCoutput <- ldsc(traits = traits_munged, sample.prev = sample.prev,
                   population.prev = population.prev, ld = ld, wld = wld,
                   trait.names = trait.names, n.blocks = 200, ldsc.log = 'PathGPS_15trait')

#%% 8. Export independent genetic and residual covariance benchmarks
S <- as.matrix(LDSCoutput$S)
I <- as.matrix(LDSCoutput$I)
V <- LDSCoutput$V
rownames(S) <- colnames(S) <- trait.names
rownames(I) <- colnames(I) <- trait.names
write.csv(S, file.path(output_dir, 'S_genetic_cov.csv'))
write.csv(I, file.path(output_dir, 'I_intercept.csv'))
write.csv(V, file.path(output_dir, 'V_sampling_cov.csv'))
saveRDS(LDSCoutput, file.path(output_dir, 'LDSCoutput_15traits.rds'))

# Positive h2 is necessary to define standardized genetic correlations.
h2 <- diag(S)
if (any(!is.finite(h2) | h2 <= 0)) {
  warning('Nonpositive/invalid LDSC h2 for: ',
          paste(trait.names[!is.finite(h2) | h2 <= 0], collapse = ', '),
          '; genetic correlation entries for these traits will be NA.')
}
scale_h2 <- sqrt(ifelse(is.finite(h2) & h2 > 0, h2, NA_real_))
G <- S / outer(scale_h2, scale_h2)
diag(G) <- ifelse(is.finite(scale_h2), 1, NA_real_)
dimnames(G) <- list(trait.names, trait.names)
G_abs <- abs(G)
write.csv(G, file.path(output_dir, 'G_genetic_corr.csv'))
write.csv(G_abs, file.path(output_dir, 'G_abs_genetic_corr.csv'))

# Cross-trait LDSC intercepts indicate covariance of GWAS Z errors,
# compatible with shared subjects/phenotypic covariance and confounding.
# They are NOT uniquely environmental covariance estimates.
I_off <- I
I_abs <- abs(I)
diag(I_off) <- diag(I_abs) <- 0
write.csv(I_off, file.path(output_dir, 'I_cross_trait_only.csv'))
write.csv(I_abs, file.path(output_dir, 'I_abs_cross_trait.csv'))
write.csv(data.frame(trait = trait.names, LDSC_h2 = h2,
                     LDSC_univariate_intercept = diag(I)),
          file.path(output_dir, 'trait_heritability_intercepts.csv'), row.names = FALSE)

ij <- which(upper.tri(S), arr.ind = TRUE)
pairs <- data.table(trait1 = trait.names[ij[, 1]], trait2 = trait.names[ij[, 2]],
                    genetic_covariance = S[ij], genetic_correlation = G[ij],
                    absolute_genetic_correlation = abs(G[ij]),
                    cross_trait_intercept = I[ij], absolute_intercept = abs(I[ij]))
fwrite(pairs, file.path(output_dir, 'LDSC_pairwise_105.csv'))
cat('\nOutput matrices saved under ', normalizePath(output_dir), '\n', sep = '')
print(pairs[order(-absolute_genetic_correlation)][1:20])

