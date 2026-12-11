# Self-contained plotting entry point; input data are bundled beside code.
args0<-commandArgs(trailingOnly=FALSE)
code_file<-normalizePath(sub('^--file=','',grep('^--file=',args0,value=TRUE)[1]))
PACKAGE<-dirname(dirname(normalizePath(code_file)));KEY<-'S14c'
input_dir<-file.path(PACKAGE,'input',KEY);out_dir<-PACKAGE;result_dir<-file.path(PACKAGE,'input',KEY)
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE);dir.create(result_dir,recursive=TRUE,showWarnings=FALSE)
source(file.path(PACKAGE,'input/shared/common.R'))
figure_paths<-function(...)list(input=input_dir,output=out_dir,results=result_dir)
.paths<-figure_paths()
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
root<-input_dir
source_metrics <- fread(file.path(input_dir,'candidate_metric_bootstrap.csv'))
d <- rbindlist(list(source_metrics[,.(clock=tissue,n_features,selected,metric='mae',value=mae,lower=mae_lo,upper=mae_hi)],source_metrics[,.(clock=tissue,n_features,selected,metric='pearson_r',value=pearson_r,lower=r_lo,upper=r_hi)]))
order_t<-c('Muscle','Heart','Pancreas','Skin','Liver','Adrenal_Gland','Lung','Gallbladder','Whole_Blood')
palette <- fread(file.path(PACKAGE, "input", "S14b", "tissues.tsv"))
stopifnot(!anyDuplicated(palette$tissue_group), setequal(order_t, palette$tissue_group))
tissue_colors <- setNames(palette$colour, palette$tissue_group)
pretty<-function(x){x<-gsub('_',' ',x);x<-gsub('Adrenal Gland','Adrenal gland',x,fixed=TRUE);gsub('Whole Blood','Whole blood',x,fixed=TRUE)}
make<-function(t,metric_name,i){
 z<-d[clock==t & metric==metric_name]
 z[,x:=seq_len(.N)]; selected<-z[selected==TRUE,x]; mae_row <- d[clock == t & metric == 'mae']; best_n <- mae_row$n_features[which.min(mae_row$value)]; selected_points <- z[n_features == best_n]; stopifnot(nrow(selected_points) == 1L)
 line_col <- unname(tissue_colors[t])
 ggplot(z,aes(x,value))+
 geom_vline(xintercept=selected,linetype='dashed',linewidth=.32,colour='#C98973')+
 geom_ribbon(aes(ymin=lower,ymax=upper),fill=line_col,alpha=.15,colour=NA)+
 geom_line(colour=line_col,linewidth=.6,lineend='round',linejoin='round')+
 geom_point(data=selected_points, shape=21, fill='#C15942', colour='white', stroke=.35, size=1.75)+
 scale_x_continuous(breaks=unique(c(1,selected,nrow(z))),labels=function(x)z$n_features[x],expand=expansion(mult=c(.05,.05)))+
 scale_y_continuous(n.breaks=3,expand=expansion(mult=c(.05,.08)))+
 labs(title=if(metric_name=='mae')pretty(t) else NULL,x=NULL,y=if(i==1)if(metric_name=='mae')'MAE (years)' else "Pearson's r" else NULL)+
 theme_classic(base_size=8)+theme(panel.grid=element_blank(),plot.title=element_text(face='plain',size=9.5,hjust=.5,margin=margin(b=2)),
 axis.text=element_text(color='black',size=8),axis.text.y=element_text(color='black',size=6.5),axis.text.x=if(metric_name=='mae')element_blank() else element_text(color='black',size=7.5,angle=60,hjust=1),
 axis.ticks.x=if(metric_name=='mae')element_blank() else element_line(),axis.title=element_text(color='black',face='plain',size=9),axis.title.y=element_text(color='black',face='plain',size=9),
 axis.ticks=element_line(colour="#687482",linewidth=.25),axis.ticks.length=grid::unit(1.5,"pt"),plot.margin=margin(2,1.5,2,1.5))
}
top <- lapply(seq_along(order_t), function(i) make(order_t[i], 'mae', i))
bottom <- lapply(seq_along(order_t), function(i) make(order_t[i], 'pearson_r', i))
xtitle <- wrap_elements(full = grid::textGrob('Number of RFE features', gp = grid::gpar(fontsize = 11)))
columns <- seq_along(order_t)
layout <- c(area(1L, columns), area(2L, columns), area(3L, 1L, 3L, length(columns)))
p <- wrap_plots(c(top, bottom, list(xtitle)), design = layout, heights = c(1, 1, .08))
grDevices::pdf(file.path(out_dir,'S14c.pdf'),width=10.7917,height=3.055555556,useDingbats=FALSE);print(p);dev.off()
