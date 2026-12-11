# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(normalizePath(code_file)));KEY<-'S15a_b'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-PACKAGE;result_dir<-file.path(PACKAGE,'input',KEY)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'input/shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(jsonlite)})
input <- file.path(.paths$input,'keep_tissue_shared','permutation')
null <- fread(file.path(input,'per_tissue_permutation_values.csv'))
stats <- fread(file.path(input,'per_tissue_permutation_summary.csv'))
stopifnot(all(c('permuted_r','permuted_mae') %in% names(null)),
          all(c('actual_mae','pearson_permutation_p','mae_permutation_p') %in% names(stats)),
          nrow(stats)==9L,nrow(null)==900000L,
          all(null[,.N,by=tissue]$N==100000L))
# Reconstruct pooled permutation metrics from tissue-specific sufficient statistics.
# Each permutation index combines one within-tissue shuffle from every tissue.
donor <- fread(file.path(.paths$input,'keep_tissue_shared','model','donor_level_predictions.csv'))
stopifnot(nrow(donor)==293L,uniqueN(donor$donor)==68L)
weights <- donor[,.(n=.N,mean_y=mean(true_age),mean_p=mean(predicted_age),
  within_den=sqrt(sum((true_age-mean(true_age))^2)*sum((predicted_age-mean(predicted_age))^2))),by=tissue]
ybar <- mean(donor$true_age); pbar <- mean(donor$predicted_age)
den <- sqrt(sum((donor$true_age-ybar)^2)*sum((donor$predicted_age-pbar)^2))
between <- weights[,sum(n*(mean_y-ybar)*(mean_p-pbar))]
combined <- merge(null,weights,by='tissue')
pooled_null <- combined[,.(pearson_r=(sum(permuted_r*within_den)+between)/den,
  mae=sum(n*permuted_mae)/sum(n)),by=permutation]
stopifnot(nrow(pooled_null)==100000L)
overall_r <- cor(donor$true_age,donor$predicted_age)
overall_mae <- mean(abs(donor$true_age-donor$predicted_age))
overall_r_p <- (1+sum(abs(pooled_null$pearson_r)>=abs(overall_r)))/100001
overall_mae_p <- (1+sum(pooled_null$mae<=overall_mae))/100001
fwrite(data.table(n_profiles=293L,n_unique_donors=68L,pearson_r=overall_r,
  mae=overall_mae,pearson_permutation_p=overall_r_p,mae_permutation_p=overall_mae_p,
  n_permutations=100000L),file.path(result_dir,'overall_permutation_summary.csv'))
fwrite(pooled_null,file.path(result_dir,'overall_permutation_values.csv'))
order_t <- as.character(stats[order(-pearson_r),tissue])
palette <- fread(file.path(PACKAGE, "input", "S14b", "tissues.tsv"))
stopifnot(!anyDuplicated(palette$tissue_group), setequal(order_t, palette$tissue_group))
colors <- setNames(palette$colour, palette$tissue_group)[order_t]
stats <- stats[match(order_t,tissue)]
legend_labels <- setNames(gsub('_',' ',stats$tissue),stats$tissue)
null[,tissue:=factor(tissue,levels=order_t)]
stats[,tissue:=factor(tissue,levels=order_t)]
fill_alpha <- .18
render_checks <- list()
overlay <- function(metric) {
  if(metric=='r') {
    g <- null[,.(tissue,value=permuted_r)]
    observed <- stats[,.(tissue,value=pearson_r)]
    breaks <- seq(-1,1,length.out=61)
    title <- "Pearson's r"; xlab <- "Pearson's r"
    overall_label <- bquote(.(sprintf("Overall r = %.3f,", overall_r)) ~ italic(P) ~ .(sprintf("= %.2g", overall_r_p)))
  } else {
    g <- null[,.(tissue,value=permuted_mae)]
    observed <- stats[,.(tissue,value=actual_mae)]
    extent <- range(g$value,observed$value)
    breaks <- seq(floor(extent[[1]]),ceiling(extent[[2]]),length.out=61)
    title <- 'MAE'; xlab <- 'MAE (years)'
    overall_label <- bquote(.(sprintf("Overall MAE = %.2f years,", overall_mae)) ~ italic(P) ~ .(sprintf("= %.2g", overall_mae_p)))
  }
  stopifnot(all(is.finite(g$value)),min(g$value)>=min(breaks),max(g$value)<=max(breaks))
  p <- ggplot(g,aes(value,fill=tissue,colour=tissue))+
    geom_histogram(breaks=breaks,position='identity',alpha=fill_alpha,colour=NA)+
    geom_freqpoly(breaks=breaks,linewidth=.4,show.legend=FALSE)+
    geom_vline(data=observed,aes(xintercept=value,colour=tissue),
               linetype='dashed',linewidth=.6,show.legend=FALSE)+
    scale_fill_manual(values=colors,breaks=order_t,labels=legend_labels[order_t],
      name='Tissue',
      guide=guide_legend(ncol=9,nrow=1,byrow=TRUE,override.aes=list(alpha=.8)))+
    scale_colour_manual(values=colors,breaks=order_t,guide='none')+
    labs(title=title,subtitle=overall_label,x=xlab,y='Permutation count')+
    theme_classic(base_size=10)+
    theme(plot.title=element_text(face='plain',size=11,colour='black',hjust=.5),
          plot.subtitle=element_text(face='plain',size=9,colour='black',hjust=.5),
          axis.title=element_text(face='plain',size=10,colour='black'),
          axis.text=element_text(face='plain',size=9,colour='black'),
          axis.line=element_line(linewidth=.35,colour='black'),
          axis.ticks=element_line(linewidth=.35,colour='black'),
          legend.position='bottom',legend.title.position='left',
          legend.title=element_text(face='plain',size=8.5,colour='black',hjust=.5),
          legend.text=element_text(face='plain',size=8,colour='black'),
          legend.key.width=grid::unit(11,'pt'),legend.key.height=grid::unit(9,'pt'),
          legend.spacing.x=grid::unit(3,'pt'),legend.margin=margin(2,0,0,0),
          plot.margin=margin(5,7,4,5))
  if(metric=='r')p <- p+scale_x_continuous(breaks=c(-1,-.5,0,.5,1))+coord_cartesian(xlim=c(-1,1))
  built <- ggplot_build(p)
  hist_counts <- as.data.table(built$data[[1]])[,.(displayed_permutations=sum(count)),by=group]
  stopifnot(nrow(hist_counts)==9L,all(hist_counts$displayed_permutations==100000L),
            nrow(built$data[[3]])==9L,
            all(built$data[[1]]$alpha==fill_alpha),
            identical(toupper(as.character(built$data[[3]]$colour)),toupper(unname(colors[order_t]))),
            all(built$data[[3]]$linetype=='dashed'))
  hist_counts[,`:=`(metric=metric,tissue=order_t[group],
                    observed=observed$value[group],tissue_color=unname(colors[order_t[group]]))]
  render_checks[[metric]] <<- hist_counts
  p
}
p_r <- overlay('r')
p_mae <- overlay('mae')
figure <- (p_r | p_mae)+plot_layout(guides='collect') &
  theme(legend.position='bottom')
output <- file.path(.paths$output,'S15a_b.pdf')
grDevices::pdf(output,width=8,height=3.4,bg='white',useDingbats=FALSE)
print(figure)
dev.off()
fwrite(rbindlist(render_checks),file.path(result_dir,'histogram_render_audit.csv'))
write_json(list(output='S15a_b.pdf',width_inches=8,height_inches=3.4,
  layout="Pearson's r left; MAE right; nine tissue distributions overlaid in each panel",
  fill_alpha=fill_alpha,observed_lines='dashed and matched to each tissue color',
  n_permutations_per_tissue=100000,tissue_colors=as.list(colors),
  legend='Tissue',legend_columns=9,legend_rows=1,n_tissues=9,
  legacy_originals_archived=TRUE,method='fixed OOF predictions; shared within-tissue age-label permutations'),
  file.path(result_dir,'layout_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
cat('Created S15a_b.pdf.\n')
