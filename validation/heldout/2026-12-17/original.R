# Independent calls to the installed upstream packages. No port dependencies.
suppressPackageStartupMessages(library(TwoSampleMR))
data.table::setDTthreads(1)
options(width=200)
args <- commandArgs(TRUE)
dest <- args[1]
dir.create(dest,showWarnings=FALSE)
calls <- read.delim("calls",header=FALSE,col.names=c("name","cmd"))
readtab <- function(path) {
  h <- strsplit(readLines(path,n=1),"\t")[[1]]
  cls <- ifelse(grepl("^(SNP|id|rsid|exposure|outcome|.*allele)",h),"character",NA_character_)
  read.delim(path,na.strings=c("NA",""),quote="",colClasses=cls,check.names=FALSE)
}
render <- function(x) {
  if(is.double(x)) sprintf("%.17g",x) else as.character(x)
}
chain <- function(d,file) {
  d[] <- lapply(d,render)
  write.table(d,paste0("in/",file),quote=FALSE,sep="\t",row.names=FALSE)
}
norm <- function(s) gsub("/tmp/Rtmp[^/]+/file[[:alnum:]]+","{tmp}",s)
run <- function(name,cmd,paired=FALSE) {
  a <- strsplit(cmd," ")[[1]]
  has <- function(k) paste0("--",k) %in% a
  opt <- function(k,def=NULL) if(has(k)) a[match(paste0("--",k),a)+1] else def
  num <- function(k,d) as.numeric(opt(k,d))
  vec <- function(k,d) if(has(k)) strsplit(opt(k),",")[[1]] else d
  seed <- num("seed",1)
  set.seed(seed)
  warnings <- errors <- character()
  tables <- list()
  status <- 0L
  attempt <- function(expr,code=3L) {
    tryCatch(withCallingHandlers(suppressMessages(expr), warning=function(w) {
      warnings <<- c(warnings,norm(conditionMessage(w)))
      invokeRestart("muffleWarning")
    }),error=function(e) {
      errors <<- c(errors,norm(conditionMessage(e)))
      status <<- code
      NULL
    })
  }
  emit <- function(k,d) {
    if(!is.null(d)) {
      if(!is.null(tables[[k]]) && !ncol(d)) return()
      if(!is.null(tables[[k]]) && ncol(tables[[k]])) d <- rbind(tables[[k]],d)
      tables[[k]] <<- d
    }
  }
  if(a[1] %in% c("mr","presso")) {
    input <- readtab(opt("dat"))
    groups <- list(input)
    if(paired) {
      group <- interaction(input$id.exposure,input$id.outcome,drop=TRUE)
      groups <- lapply(unique(group),function(g) input[group==g,])
    }
    for(d in groups) {
      s <- if(paired) as.numeric(seeds[[paste(seed,d$id.exposure[1],d$id.outcome[1])]]) else seed
      if(a[1]=="mr") {
        p <- default_parameters()
        for(k in c("nboot","penk","phi","alpha")) p[[k]] <- num(k,p[[k]])
        methods <- vec("method-list",subset(mr_method_list(),use_by_default)$obj)
        if(identical(methods,"all")) methods <- setdiff(mr_method_list()$obj,c("mr_raps","mr_ivw_radial"))
        analyze <- function(k,expr) {
          if(paired) set.seed(s)
          emit(k,attempt(expr,if(paired) 1L else 3L))
        }
        if(opt("mr","true")=="true") analyze("mr",mr(d,p,methods))
        if(has("heterogeneity")) analyze("heterogeneity",mr_heterogeneity(d,p,
            vec("heterogeneity-method-list",c("mr_egger_regression","mr_ivw"))))
        if(has("pleiotropy")) analyze("pleiotropy",mr_pleiotropy_test(d))
        if(has("singlesnp")) analyze("singlesnp",mr_singlesnp(d,p,opt("single-method","mr_wald_ratio"),
            vec("all-method",c("mr_ivw","mr_egger_regression"))))
        if(has("leaveoneout")) analyze("leaveoneout",mr_leaveoneout(d,p,
            get(opt("leaveoneout-method","mr_ivw"))))
        if(has("directionality")) analyze("directionality",directionality_test(d))
        if(has("steiger-filtering")) analyze("steiger_filtering",steiger_filtering(d))
      } else {
        nb <- num("NbDistribution",1000)
        sig <- num("SignifThreshold",0.05)
        set.seed(s)
        v <- if(has("run-mr-presso")) attempt(run_mr_presso(d,nb,sig)[[1]],if(paired) 1L else 3L) else
          attempt(MRPRESSO::mr_presso("beta.outcome","beta.exposure","se.outcome","se.exposure",
            if(has("all-rows")) d else subset(d,mr_keep),has("OUTLIERtest"),has("DISTORTIONtest"),sig,nb,s),1L)
        if(!is.null(v)) {
          emit("presso",v[[1]])
          g <- v[[2]][[1]]
          dt <- v[[2]][["Distortion Test"]]
          emit("presso_global",data.frame(RSSobs=g$RSSobs,Pvalue=g$Pvalue,
               indices=if(is.null(dt)) NA else paste(dt[[1]],collapse=","),
               coef=if(is.null(dt)) NA else dt[[2]],p=if(is.null(dt)) NA else dt[[3]]))
          ot <- v[[2]][["Outlier Test"]]
          if(!is.null(ot)) emit("presso_outliers",data.frame(row=as.integer(rownames(ot)),
              SNP=d$SNP[as.integer(rownames(ot))],ot))
        }
      }
    }
  }
  if(a[1]=="harmonise") {
    e <- readtab(opt("exposure"))
    o <- readtab(opt("outcome"))
    action <- vec("action","2")
    act <- if(all(grepl("L$",action))) as.integer(sub("L$","",action)) else as.numeric(action)
    h <- attempt(harmonise_data(e,o,act))
    emit("harmonised",h)
    if(name %in% c("align","public")) chain(h,if(name=="align") "aligned" else "public")
  }
  if(a[1]=="mv") {
    e <- readtab(opt("exposures"))
    o <- readtab(opt("outcome"))
    fun <- opt("function","mv_multiple")
    if(has("harmonise")) {
      m <- attempt(mv_harmonise_data(e,o,num("harmonise-strictness",2)))
    } else {
      ids <- unique(e$id.exposure)
      mat <- function(k) {
        v <- sapply(ids,function(id) e[[k]][e$id.exposure==id])
        rownames(v) <- o$SNP
        v
      }
      m <- list(exposure_beta=mat("beta.exposure"),exposure_pval=mat("pval.exposure"),
                exposure_se=mat("se.exposure"),outcome_beta=o$beta.outcome,
                outcome_se=o$se.outcome,outcome_pval=o$pval.outcome,
                expname=unique(e[c("id.exposure","exposure")]),outname=unique(o[c("id.outcome","outcome")]))
    }
    if(!is.null(m) && fun=="mv_harmonise_data") {
      emit("mvdat_expname",m$expname)
      emit("mvdat_outname",m$outname)
      emit("mvdat_exposures",data.frame(SNP=rownames(m$exposure_beta)[row(m$exposure_beta)],
           id.exposure=colnames(m$exposure_beta)[col(m$exposure_beta)],
           beta.exposure=c(m$exposure_beta),se.exposure=c(m$exposure_se),pval.exposure=c(m$exposure_pval)))
      emit("mvdat_outcome",data.frame(SNP=rownames(m$exposure_beta),beta.outcome=m$outcome_beta,
           se.outcome=m$outcome_se,pval.outcome=m$outcome_pval))
    } else if(!is.null(m)) {
      pars <- list(mvdat=m,pval_threshold=num("pval-threshold",5e-8))
      if(fun %in% c("mv_multiple","mv_residual")) {
        pars$intercept <- has("intercept")
        pars$instrument_specific <- has("instrument-specific")
      }
      z <- attempt(do.call(fun,pars))
      if(!is.null(z)) {
        emit("mv",z$result)
        if(!is.null(z$marginal_outcome)) emit("mv_marginal_outcome",as.data.frame(z$marginal_outcome))
        for(i in seq_along(z$plots)) {
          plot <- z$plots[[i]]
          emit("mv_plots",data.frame(id.exposure=colnames(m$exposure_beta)[i],
             plot$data,xlab=plot$labels$x,ylab=plot$labels$y))
        }
      }
    }
  }
  if(a[1] %in% c("ld","clump")) {
    unlink(c("raw.ld","raw.log","raw.clumped"))
    bp <- opt("bfile")
    binary <- normalizePath("plink-record")
    if(a[1]=="ld") {
      mat <- attempt(ieugwasr::ld_matrix_local(readLines(opt("variants")),bp,binary,
                                              opt("with-alleles","true")=="true",threads=1))
      if(!is.null(mat)) emit("ld",data.frame(variant=rownames(mat),mat,check.names=FALSE))
    } else {
      z <- attempt(do.call(getExportedValue("ieugwasr",opt("function","ld_clump")),
          list(dat=readtab(opt("in")),clump_kb=num("clump-kb",10000),clump_r2=num("clump-r2",0.001),
               clump_p=num("clump-p",0.99),bfile=bp,plink_bin=binary,threads=1)))
      emit("clumped",z)
      if(name=="select") chain(z,"selected")
    }
    if(has("plink-files")) {
      for(suffix in c("ld","clumped")) {
        src <- paste0("raw.",suffix)
        if(file.exists(src)) file.copy(src,file.path(dest,paste(name,suffix,sep=".")),overwrite=TRUE)
      }
      log <- norm(readLines("raw.log"))
      stable <- grep("loaded|remaining|pass filters|clumps formed|significant|^Warning|^Error|founders|phenotype|--extract:|--clump:",log,value=TRUE)
      writeLines(stable,file.path(dest,paste0(name,".log")))
    }
  }
  encode <- function(df) list(names=names(df),types=unname(vapply(df,typeof,"")),
                            values=unname(lapply(df,render)))
  out <- list(status=status,warnings=warnings,errors=errors,tables=lapply(tables,encode))
  jsonlite::write_json(out,file.path(dest,paste0(name,if(paired) ".pair.json" else ".json")),na="string")
}
st <- read.delim("seeds",header=FALSE,sep="\t")
seeds <- setNames(st[[2]],st[[1]])
for(i in seq_len(nrow(calls))) {
  k <- calls$name[i]
  if(length(args)>1 && !grepl(args[2],k)) next
  message("Running ",k)
  run(k,calls$cmd[i])
  if(grepl("^(mr|presso) ",calls$cmd[i])) run(k,calls$cmd[i],TRUE)
}
