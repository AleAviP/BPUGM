make_report <- function(refit=FALSE) {
  for(pkg in c("ggplot2","xtable")) if(!requireNamespace(pkg,quietly=TRUE)) stop("Install ",pkg)
  methods <- c("BPUGM","GemBag","FGL","GGL","GLASSO")
  scores <- c("BalancedAccuracy","Sensitivity","Specificity","Accuracy","ROC_AUC","AveragePrecision")
  metrics <- c(scores,"Seconds")
  headers <- c("Balanced accuracy","Sensitivity","Specificity","Accuracy","ROC AUC","AP","Time (s)")
  dims <- c(20L,50L,100L)
  plan <- do.call(rbind,lapply(dims,function(p) {
    tags <- if(p==20) c("010","025","050") else c("001","0025","005")
    sc <- rep(1:4,each=3)
    data.frame(Setting=paste0("s",sc,"_p",p,"_d0p",rep(tags,4)),Scenario=sc,P=p,
      s=rep(paste0("0.",tags),4),stringsAsFactors=FALSE)
  }))
  if(refit) {
    key <- function(x) paste(x$Replicate,x$Method,sep=":")
    expected <- key(expand.grid(Replicate=1:100,Method=methods))
    read_one <- function(i) {
      z <- plan[i,]; id <- z$Setting
      paths <- file.path("results",id)
      paths <- paths[dir.exists(paths)]
      if(!length(paths)) stop("No results for ",id)
      fail <- function(msg) stop(id,": ",msg,call.=FALSE)
      pieces <- lapply(paths,function(path) {
        get_csv <- function(name) {
          f <- file.path(path,name)
          if(!file.exists(f)) fail(paste("Missing",f))
          x <- read.csv(f,stringsAsFactors=FALSE)
          if(!all(c("Setting","Replicate","Method","DataSeed","P","Q","N","DensityLabel") %in% names(x)) ||
             !isTRUE(all(x$Setting==id & x$P==z$P & x$Q==4 & x$N==50 &
                x$DensityLabel==as.numeric(z$s) & x$DataSeed==x$Replicate))) fail(paste("Unexpected metadata:",f))
          x
        }
        st <- get_csv("fit_status.csv")
        if(!all(c("Status","Seconds") %in% names(st)) || !isTRUE(all(st$Status=="accepted"))) fail(paste("Inspect fit_status.csv in",path))
        m <- get_csv("replicate_metrics.csv")
        if(!all(c("Profile","Primary",scores,"TP","FN","FP","TN") %in% names(m))) fail("Missing performance columns")
        m <- m[which(as.logical(m$Primary) & m$Profile=="pooled"),]
        if(anyDuplicated(key(m)) || anyDuplicated(key(st)) || !setequal(key(m),key(st))) fail(paste("Status/metric keys disagree in",path))
        m$Seconds <- st$Seconds[match(key(m),key(st))]
        m$Source <- path
        m[,c("Setting","Replicate","Method",metrics,"TP","FN","FP","TN","Source")]
      })
      m <- do.call(rbind,pieces)
      if(nrow(m)!=500L || anyDuplicated(key(m)) || !setequal(key(m),expected))
        fail(paste("Expected 500 unique fits for replicates 1-100; found",nrow(m),". Check all splits."))
      vals <- as.matrix(m[scores])
      if(!is.numeric(vals)||any(!is.finite(vals))||any(vals<0|vals>1)||
         any(!is.finite(m$Seconds)|m$Seconds<0)) fail("Invalid or missing pooled metrics or time")
      if(!isTRUE(all(m$TP+m$FN+m$FP+m$TN==4*choose(z$P,2))) ||
         length(unique(m$TP+m$FN))!=1L ||
         max(abs(m$BalancedAccuracy-(m$Sensitivity+m$Specificity)/2))>1e-8) fail("Pooled counts or balanced accuracy disagree")
      m$P <- z$P; m$Scenario <- z$Scenario; m$s <- z$s
      m
    }
    d <- do.call(rbind,lapply(seq_len(nrow(plan)),read_one))

  } else {
    d <- read.csv("data/pooled_metrics.csv", colClasses=c(s="character"),stringsAsFactors=FALSE)
  }
  manifest <- read.csv("settings.csv")
  idx <- match(d$Setting,plan$Setting)
  stopifnot(nrow(d)==18000L,!anyDuplicated(d[c("Setting","Replicate","Method")]),
    all(d$Method %in% methods),all(d$Replicate %in% 1:100),!anyNA(idx),
    all(d$P==plan$P[idx]),all(d$s==plan$s[idx]),all(d$Scenario==plan$Scenario[idx]),
    all(d$TP+d$FN==manifest$Edges[match(d$Setting,manifest$Setting)]),
    all(d$TP+d$FN+d$TN+d$FP==4*choose(d$P,2)),
    all(is.finite(as.matrix(d[metrics]))),all(d$Seconds>=0),
    max(abs(d$BalancedAccuracy-(d$Sensitivity+d$Specificity)/2))<1e-8)
  mode <- if(refit) "refit" else "archived"
  out <- file.path("paper_outputs",paste0(mode,"-",format(Sys.time(),"%Y%m%d-%H%M%S"),"-",Sys.getpid()))
  fig <- file.path(out,"Figures"); tab <- file.path(out,"Tables")
  if(file.exists(out)||!dir.create(fig,recursive=TRUE)||!dir.create(tab)) stop("Cannot create new output directory")
  write.csv(d,file.path(out,"pooled_metrics.csv"),row.names=FALSE)
  cols <- c(BPUGM="#0072B2",GemBag="#D55E00",FGL="#009E73",GGL="#CC79A7",GLASSO="#E69F00")
  labs <- c(BalancedAccuracy="Balanced accuracy",ROC_AUC="ROC AUC")
  plots <- list()
  for(p in dims) for(metric in names(labs)) {
    v <- d[d$P==p,]
    v$Method <- factor(v$Method,levels=methods)
    v$Scenario <- factor(paste("Scenario",v$Scenario))
    v$Density <- factor(paste("s =",v$s))
    v$Value <- v[[metric]]
    bp <- aggregate(Value~Scenario+Density,v[v$Method=="BPUGM",],mean)
    lo <- floor(min(v$Value)*10)/10
    plot <- ggplot2::ggplot(v,ggplot2::aes(x=Method,y=Value,fill=Method))+
      ggplot2::geom_hline(data=bp,ggplot2::aes(yintercept=Value),colour=cols[["BPUGM"]],linetype="dashed",linewidth=.35)+
      ggplot2::geom_violin(trim=TRUE,scale="width",alpha=.55,linewidth=.35)+
      ggplot2::stat_summary(fun=mean,geom="point",shape=21,size=1.7,fill="white")+
      ggplot2::facet_grid(Scenario~Density)+ggplot2::scale_fill_manual(values=cols)+
      ggplot2::scale_y_continuous(breaks=seq(lo,1,.1),expand=c(0,0))+
      ggplot2::coord_cartesian(ylim=c(lo-.02,1.015))+
      ggplot2::labs(x=NULL,y=labs[[metric]])+
      ggplot2::theme_bw(base_size=10)+
      ggplot2::theme(legend.position="none",panel.grid.minor=ggplot2::element_blank(),
        panel.grid.major.x=ggplot2::element_blank(),axis.text.x=ggplot2::element_text(angle=30,hjust=1))
    nm <- paste0("p",p,"_",metric,"_violin")
    plots[[nm]] <- plot
    for(ext in c("pdf","png")) ggplot2::ggsave(file.path(fig,paste0(nm,".",ext)),
      plot=plot,width=10,height=10,dpi=300,bg="white")
  }
  # Unrounded statistics and formatted mean (Monte Carlo SE).
  long <- do.call(rbind,lapply(seq_len(nrow(plan)),function(i) {
    z <- plan[i,]; v <- d[d$Setting==z$Setting,]
    do.call(rbind,lapply(methods,function(method) {
      y <- v[v$Method==method,metrics,drop=FALSE]
      data.frame(Setting=z$Setting,Scenario=z$Scenario,p=z$P,s=z$s,Method=method,
        Metric=metrics,Mean=unname(colMeans(y)),MCSE=unname(vapply(y,sd,numeric(1)))/sqrt(nrow(y)),
        Replicates=nrow(y),stringsAsFactors=FALSE)
    }))
  }))
  if(!refit) {
    ref <- read.csv("data/table_check.csv")
    keys <- function(x) paste(x$Setting,x$Method,x$Metric)
    ix <- match(keys(long),keys(ref))
    stopifnot(length(ix)==1260L,!anyNA(ix),!anyDuplicated(ix),
              max(abs(long$Mean-ref$Mean[ix]))<=0.0005000001,
              max(abs(long$MCSE-ref$MCSE[ix]))<=0.0005000001)
  }
  write.csv(long,file.path(tab,"summary_unrounded.csv"),row.names=FALSE)
  tables <- xtables <- list()
  bs <- intToUtf8(92)
  endrow <- paste0(bs,bs)
  for(sc in 1:4) {
    h <- long[long$Scenario==sc,]
    t <- h[h$Metric==metrics[1],c("p","s","Method")]
    rownames(t) <- NULL
    for(j in seq_along(metrics)) {
      a <- h[h$Metric==metrics[j],]
      t[[headers[j]]] <- sprintf("%.3f (%.3f)",a$Mean,a$MCSE)
    }
    stopifnot(nrow(t)==45L)
    name <- paste0("scenario_",sc,"_performance")
    label <- paste0("tab:",name)
    cap <- paste0("Scenario ",sc,". Means (Monte Carlo standard errors) across 100 replicates. ",
      "Four profiles are pooled within each replicate, with 50 observations per profile. ",
      "AP denotes average precision (stepwise area under the precision--recall curve). ",
      "Time includes tuning and fitting in seconds.")
    tables[[name]] <- t
    xtables[[name]] <- xtable::xtable(t,caption=cap,label=label)
    write.csv(t,file.path(tab,paste0(name,".csv")),row.names=FALSE)
    # Styled tabular uses dimension panels to keep all seven measures legible.
    tex <- c("\\begin{table}[p]","\\centering",paste0("\\caption{",cap,"}"),
      paste0("\\label{",label,"}"),"\\setlength{\\tabcolsep}{3pt}","\\renewcommand{\\arraystretch}{1.05}",
      "\\resizebox{\\linewidth}{!}{%","\\begin{tabular}{llrrrrrrr}","\\toprule",
      "\\rowcolor[HTML]{1F4E78}",
      paste(paste0("\\textcolor{white}{\\textbf{",c("$s$","Method","Bal. acc.","Sensitivity","Specificity","Accuracy","ROC AUC","AP","Time (s)"),"}}",collapse=" & "),endrow))
    for(p in dims) {
      tex <- c(tex,"\\midrule",paste0("\\multicolumn{9}{c}{\\textbf{$p=",p,"$}} ",endrow))
      v <- t[t$p==p,]
      for(i in seq_len(nrow(v))) {
        first <- (i-1L)%%5L==0L
        if(first) tex <- c(tex,"\\rowcolor[HTML]{DAE8FC}")
        cells <- c(if(first) v$s[i] else "",paste0("\\textbf{",v$Method[i],"}"),unlist(v[i,headers],use.names=FALSE))
        tex <- c(tex,paste(paste(cells,collapse=" & "),endrow))
      }
    }
    tex <- c(tex,"\\bottomrule","\\end{tabular}%","}","\\end{table}")
    writeLines(tex,file.path(tab,paste0(name,".tex")))
  }
  writeLines(paste0("\\input{Tables/",names(tables),".tex}"),file.path(out,"all_tables.tex"))
  saveRDS(xtables,file.path(out,"xtables.rds"))
  writeLines(c(mode,
    capture.output(sessionInfo())),file.path(out,"run_info.txt"))
  message("Checked 18,000 pooled rows. Wrote six figures (PDF/PNG) and four tables (CSV/LaTeX).")
  message(normalizePath(out))
  invisible(list(directory=normalizePath(out),tables=tables,xtables=xtables,plots=plots,summary=long))
}
