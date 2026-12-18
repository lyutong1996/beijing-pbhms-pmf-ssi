#!/usr/bin/env Rscript
# Complete SSI/source-identification workflow (not source apportionment).
# Ordered: source data -> missingness -> imputation -> correlation screen ->
# RF importance (top 10 by mean decrease in Gini) -> repeated CV tuning ->
# ambient monthly data -> MICE -> five-seed probability prediction ->
# diagnostics, tables and ggplot2 figures.
#
# Usage: Rscript 03_SSI_RandomForest.R ambient_fingerprints.csv source_fingerprints.csv ssi_results
# ambient_fingerprints.csv is GB18030-encoded; source_fingerprints.csv is UTF-8.
# Both CSV files must use English headers:
#   source_type (factor levels: Motor vehicle / Coal combustion / Comprehensive dust),
#   subtype, sample_id, source_detail, sampling_info.
suppressPackageStartupMessages({
  library(R6); library(randomForest); library(caret); library(mice)
  library(missForest); library(dplyr); library(tidyr); library(ggplot2)
  library(scales)
})
args <- commandArgs(trailingOnly = TRUE)
ambient_path <- if (length(args) >= 1) args[1] else "ambient_fingerprints.csv"
source_path  <- if (length(args) >= 2) args[2] else "source_fingerprints.csv"
output_dir   <- if (length(args) >= 3) args[3] else "ssi_results"

SSIConfig <- R6Class("SSIConfig", public = list(
  seed = 123L, miss_cutoff = .30, cor_cutoff = .70,
  ntree_grid = c(100L,300L,500L), mtry_grid = c(2L,3L,4L,5L),
  cv_k = 5L, cv_repeats = 10L, final_ntree = 2000L,
  prediction_seeds = 1:5, preferred_mtry = 4L
))

SSIPipeline <- R6Class("SSIPipeline",
  public = list(
    cfg = NULL, outdir = NULL, tables = NULL, figures = NULL, source_raw = NULL,
    source_clean = NULL, source_filtered = NULL, final_data = NULL,
    selected_features = NULL, correlated_features = NULL, importance = NULL,
    cv_grid = NULL, cv_fold = NULL, best = NULL, monthly = NULL,
    predictions = NULL, prediction_sd = NULL, monthly_input = NULL,
    initialize = function(outdir) {
      self$cfg <- SSIConfig$new(); self$outdir <- outdir
      self$tables <- file.path(outdir, "tables"); self$figures <- file.path(outdir, "figures")
      dir.create(self$tables, recursive = TRUE, showWarnings = FALSE)
      dir.create(self$figures, recursive = TRUE, showWarnings = FALSE)
    },
    read_sources = function(path) {
      x <- read.csv(path, encoding = "UTF-8", check.names = TRUE)
      stopifnot(nrow(x) == 35, "source_type" %in% names(x))
      self$source_raw <- x %>% select(-ends_with(c("Al","Fe","Ca","Ba","Mn"))) %>%
        select(-any_of(c("subtype","sample_id","source_detail","sampling_info")))
      invisible(self)
    },
    missingness_screen = function() {
      x <- self$source_raw
      miss <- data.frame(feature = names(x), missing_percent = colMeans(is.na(x))*100,
        row.names = NULL) %>% filter(feature != "source_type") %>% arrange(desc(missing_percent))
      write.csv(miss, file.path(self$tables,"01_missingness.csv"), row.names = FALSE)
      high <- miss$feature[miss$missing_percent > self$cfg$miss_cutoff*100]
      x <- x[, !names(x) %in% high, drop = FALSE]; x$source_type <- factor(x$source_type)
      set.seed(self$cfg$seed); imp <- missForest(x, maxiter = 10, ntree = 100)
      self$source_clean <- imp$ximp
      write.csv(data.frame(OOB_imputation_error = imp$OOBerror),
        file.path(self$tables,"02_imputation_error.csv"), row.names = FALSE)
      p <- ggplot(miss, aes(reorder(feature,missing_percent), missing_percent)) +
        geom_col(fill = "#4C78A8") + coord_flip() +
        geom_hline(yintercept = self$cfg$miss_cutoff*100, linetype = 2, color = "red") +
        labs(x = NULL, y = "Missing values (%)") + theme_classic()
      ggsave(file.path(self$figures,"01_missingness.png"),p,width=8,height=8,dpi=400)
      invisible(self)
    },
    correlation_screen = function() {
      numeric_x <- self$source_clean %>% select(-source_type)
      cmat <- cor(numeric_x, use = "complete.obs")
      write.csv(data.frame(feature = rownames(cmat), cmat, check.names = FALSE),
        file.path(self$tables,"03_correlation_matrix.csv"), row.names = FALSE)
      pairs <- as.data.frame(as.table(cmat), stringsAsFactors = FALSE) %>%
        rename(feature_1 = Var1, feature_2 = Var2, correlation = Freq) %>%
        filter(match(feature_1,names(numeric_x)) < match(feature_2,names(numeric_x)),
               abs(correlation) >= self$cfg$cor_cutoff) %>% arrange(desc(abs(correlation)))
      write.csv(pairs,file.path(self$tables,"04_high_correlation_pairs.csv"),row.names=FALSE)
      drop <- findCorrelation(cmat, cutoff = self$cfg$cor_cutoff, names = TRUE, exact = TRUE)
      self$correlated_features <- drop
      self$source_filtered <- self$source_clean %>% select(-all_of(drop))
      write.csv(data.frame(removed_feature=drop),file.path(self$tables,"05_correlation_removed.csv"),row.names=FALSE)
      long <- as.data.frame(as.table(cmat))
      p <- ggplot(long,aes(Var1,Var2,fill=Freq))+geom_tile()+scale_fill_gradient2(low="#313695",mid="white",high="#D73027",limits=c(-1,1))+
        coord_equal()+theme_minimal(base_size=7)+theme(axis.text.x=element_text(angle=90,hjust=1),axis.title=element_blank())
      ggsave(file.path(self$figures,"02_correlation.png"),p,width=12,height=11,dpi=400)
      invisible(self)
    },
    importance_screen = function() {
      set.seed(self$cfg$seed)
      rf <- randomForest(source_type~.,data=self$source_filtered,importance=TRUE,ntree=500)
      imp <- as.data.frame(rf$importance) %>% mutate(feature=rownames(.)) %>% arrange(desc(MeanDecreaseGini))
      self$importance <- imp
      write.csv(imp,file.path(self$tables,"06_RF_importance.csv"),row.names=FALSE)
      # Top 10 features by mean decrease in Gini, as reported in the manuscript.
      selected <- imp %>% slice_head(n=10) %>% pull(feature)
      self$selected_features <- selected
      self$final_data <- self$source_filtered %>% select(source_type,all_of(selected))
      write.csv(data.frame(feature=selected),file.path(self$tables,"07_selected_features.csv"),row.names=FALSE)
      p <- ggplot(imp,aes(reorder(feature,MeanDecreaseGini),MeanDecreaseGini))+geom_col(fill="#F3A446")+
        coord_flip()+labs(x=NULL,y="Mean decrease in Gini")+theme_classic()
      ggsave(file.path(self$figures,"03_importance.png"),p,width=8,height=7,dpi=400)
      invisible(self)
    },
    tune_cv = function() {
      dat <- self$final_data; grid <- expand.grid(ntree=self$cfg$ntree_grid,mtry=self$cfg$mtry_grid)
      set.seed(self$cfg$seed)
      folds <- lapply(seq_len(self$cfg$cv_repeats),function(r)createFolds(dat$source_type,k=self$cfg$cv_k,list=TRUE,returnTrain=FALSE))
      fold_rows <- list(); counter <- 0L; grid$cv_accuracy <- NA_real_; grid$cv_kappa <- NA_real_
      for (g in seq_len(nrow(grid))) {
        vals <- numeric(); kappas <- numeric()
        for (r in seq_len(self$cfg$cv_repeats)) for (f in seq_len(self$cfg$cv_k)) {
          val <- folds[[r]][[f]]; train <- dat[-val,,drop=FALSE]; test <- dat[val,,drop=FALSE]
          model <- randomForest(source_type~.,data=train,ntree=grid$ntree[g],mtry=grid$mtry[g])
          pred <- predict(model,test); cm <- confusionMatrix(pred,test$source_type)
          acc <- unname(cm$overall["Accuracy"]); kap <- unname(cm$overall["Kappa"])
          vals <- c(vals,acc); kappas <- c(kappas,kap); counter <- counter+1L
          fold_rows[[counter]] <- data.frame(ntree=grid$ntree[g],mtry=grid$mtry[g],repeat_id=r,fold_id=f,
            accuracy=acc,kappa=kap,n_validation=nrow(test))
        }
        grid$cv_accuracy[g] <- mean(vals); grid$cv_kappa[g] <- mean(kappas,na.rm=TRUE)
      }
      best_acc <- max(grid$cv_accuracy); tied <- which(abs(grid$cv_accuracy-best_acc)<1e-12)
      preferred <- tied[grid$mtry[tied]==self$cfg$preferred_mtry]
      idx <- if(length(preferred)>0)preferred[1] else tied[1]
      self$best <- grid[idx,,drop=FALSE]; self$cv_grid <- grid; self$cv_fold <- bind_rows(fold_rows)
      write.csv(grid,file.path(self$tables,"08_CV_grid.csv"),row.names=FALSE)
      write.csv(self$cv_fold,file.path(self$tables,"09_CV_folds.csv"),row.names=FALSE)
      p <- ggplot(grid,aes(factor(mtry),cv_accuracy,color=factor(ntree),group=ntree))+geom_line()+geom_point(size=2)+
        ylim(0,1)+labs(x="mtry",y="Repeated-CV accuracy",color="ntree")+theme_classic()
      ggsave(file.path(self$figures,"04_CV_tuning.png"),p,width=7,height=4.5,dpi=400)
      invisible(self)
    },
    prepare_ambient = function(path) {
      sample <- read.csv(path,fileEncoding="GB18030",check.names=TRUE)
      stopifnot(nrow(sample)==47,!any(sample$year==2022 & sample$month==1))
      stopifnot(all(self$selected_features %in% names(sample)))
      sample$year_month <- paste(sample$year,sprintf("%02d",sample$month),sep="-")
      sample[self$selected_features] <- lapply(sample[self$selected_features],function(x)replace(x,x==0,NA))
      monthly <- sample %>% select(all_of(self$selected_features),year_month) %>% group_by(year_month) %>%
        summarise(across(everything(),~mean(.x,na.rm=TRUE)),sample_count=n(),.groups="drop") %>% arrange(year_month)
      raw_monthly <- monthly
      set.seed(self$cfg$seed)
      imp <- mice(monthly %>% select(-sample_count),method="rf",m=5,maxit=50,printFlag=FALSE,seed=self$cfg$seed)
      completed <- complete(imp,1)
      monthly <- monthly %>% mutate(across(-sample_count,~completed[[cur_column()]]))
      self$monthly_input <- monthly
      write.csv(raw_monthly,file.path(self$tables,"10_monthly_before_imputation.csv"),row.names=FALSE)
      write.csv(monthly,file.path(self$tables,"11_monthly_model_input.csv"),row.names=FALSE)
      invisible(self)
    },
    predict_stable = function() {
      runs <- lapply(self$cfg$prediction_seeds,function(s){
        set.seed(s); model <- randomForest(source_type~.,data=self$final_data,ntree=self$cfg$final_ntree,mtry=self$best$mtry)
        predict(model,newdata=self$monthly_input,type="prob")})
      arr <- simplify2array(runs); prob <- Reduce("+",runs)/length(runs); sdev <- apply(arr,c(1,2),sd)
      cls <- factor(colnames(prob)[max.col(prob)],levels=colnames(prob))
      self$predictions <- cbind(as.data.frame(prob),predicted_class=cls,self$monthly_input)
      colnames(sdev) <- paste0(colnames(prob),"_seed_SD")
      self$prediction_sd <- cbind(year_month=self$monthly_input$year_month,as.data.frame(sdev))
      write.csv(self$predictions,file.path(self$tables,"12_SSI_monthly_predictions.csv"),row.names=FALSE,fileEncoding="UTF-8")
      write.csv(self$prediction_sd,file.path(self$tables,"13_SSI_seed_SD.csv"),row.names=FALSE)
      invisible(self)
    },
    final_diagnostics = function() {
      set.seed(self$cfg$seed)
      fit <- randomForest(source_type~.,data=self$final_data,ntree=self$cfg$final_ntree,mtry=self$best$mtry,importance=TRUE)
      cm <- confusionMatrix(predict(fit,self$final_data),self$final_data$source_type)
      capture.output(list(final_model=fit,OOB_confusion=fit$confusion,apparent_training_confusion=cm),
        file=file.path(self$tables,"14_final_model_diagnostics.txt"))
      sources <- intersect(c("Motor vehicle","Coal combustion","Comprehensive dust"),names(self$predictions))
      long <- self$predictions %>% select(year_month,all_of(sources)) %>% pivot_longer(-year_month,names_to="Source",values_to="SSI") %>%
        mutate(date=as.Date(paste0(year_month,"-01")))
      gap <- long %>% distinct(Source) %>% mutate(date=as.Date("2022-01-01"),SSI=NA_real_)
      long <- bind_rows(long,gap) %>% arrange(Source,date)
      p <- ggplot(long,aes(date,SSI,color=Source,group=Source))+
        annotate("rect",xmin=as.Date("2022-01-01"),xmax=as.Date("2022-02-01"),ymin=-Inf,ymax=Inf,fill="grey65",alpha=.28)+
        annotate("text",x=as.Date("2022-01-15"),y=.625,label="Jan. 2022\nexcluded",color="grey35",size=3.1,lineheight=.95)+
        geom_line(linewidth=.9,na.rm=TRUE)+geom_point(size=2,na.rm=TRUE)+
        scale_color_manual(values=c("Comprehensive dust"="#C47F2C","Motor vehicle"="#8C4A5A","Coal combustion"="#3A6EA5"))+
        scale_y_continuous(labels=percent_format(accuracy=1),limits=c(0,.65),breaks=seq(0,.60,.10),expand=expansion(mult=c(0,.02)))+
        scale_x_date(date_breaks="1 month",date_labels="%Y-%m",expand=expansion(mult=.015))+
        labs(x=NULL,y="Source similarity index (SSI)",color=NULL)+theme_classic(base_size=11)+
        theme(axis.text.x=element_text(angle=45,hjust=1),legend.position="top",legend.key.width=unit(1.5,"lines"),
          plot.margin=margin(10,14,10,10))
      ggsave(file.path(self$figures,"05_monthly_SSI.png"),p,width=9.2,height=5.2,dpi=400,bg="white")
      ggsave(file.path(self$figures,"05_monthly_SSI.pdf"),p,width=9.2,height=5.2,bg="white")
      ggsave(file.path(self$figures,"Figure4_monthly_SSI.png"),p,width=9.2,height=5.2,dpi=400,bg="white")
      ggsave(file.path(self$figures,"Figure4_monthly_SSI.pdf"),p,width=9.2,height=5.2,bg="white")
      saveRDS(list(config=self$cfg,selected_features=self$selected_features,cv_grid=self$cv_grid,
        cv_folds=self$cv_fold,best=self$best,monthly_input=self$monthly_input,predictions=self$predictions,
        importance=self$importance,final_model=fit),file.path(self$tables,"SSI_complete_results.rds"))
      writeLines(capture.output(sessionInfo()),file.path(self$outdir,"R_session_info.txt"))
      invisible(self)
    },
    run = function(ambient,source) {
      self$read_sources(source)$missingness_screen()$correlation_screen()$importance_screen()$tune_cv()$
        prepare_ambient(ambient)$predict_stable()$final_diagnostics()
      invisible(self)
    }
  )
)
pipeline <- SSIPipeline$new(output_dir)
pipeline$run(ambient_path,source_path)
cat("SSI complete. Selected parameters: ntree =",pipeline$best$ntree,"mtry =",pipeline$best$mtry,"\n")
