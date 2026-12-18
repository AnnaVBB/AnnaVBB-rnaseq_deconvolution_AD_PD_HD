#!/usr/bin/env Rscript
# Fase 02 / dtangle: regeneracao de figuras a partir de resultados historicos.
# NAO reestima proporcoes, NAO altera TSV/RDS historicos.
# Configuracao principal: 08e / pooled_counts / 100 marcadores automáticos.
# Sensibilidade: 08g / donor_pseudobulk_mean_cpm.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
# Os rótulos científicos são UTF-8; não aceitar uma sessão com codificação incompatível.
if (!isTRUE(l10n_info()[["UTF-8"]]) || !capabilities("cairo")) {
  stop("As figuras em português exigem uma sessão UTF-8 e suporte a Cairo.")
}
source('scripts/visualization/00_plot_style.R', encoding='UTF-8')
if (!exists('tcc_ggsave', mode='function') || !exists('tcc_theme', mode='function') ||
    is.null(PLOT_PALETTES$cell)) {
  stop('O modulo 00_plot_style.R com exportacao PNG/PDF de 600 dpi nao foi encontrado.')
}

OLD <- 'results/deconvolution/dtangle'
OUT <- 'results/phase02/dtangle/figures'
dir.create(OUT, recursive=TRUE, showWarnings=FALSE)
TYPES <- c('Ex','In','Ast','Oli','Opc','Mic','End','Per')
SETS <- c('GSE125583','ROSMAP','GSE64810','GSE68719')
DISEASE <- c(GSE125583='AD', ROSMAP='AD', GSE64810='HD', GSE68719='PD')
# Rótulos curtos apenas para exibição das condições 08c e 08d.
REF_CONDITION_LABELS <- c(
  donor_quantile='Por doador\ncom normalização\nquantílica',
  donor_raw='Por doador\nsem normalização\nquantílica',
  pooled_quantile='Agregada\ncom normalização\nquantílica',
  pooled_raw='Agregada\nsem normalização\nquantílica'
)
MAIN <- 'pooled_counts'
SENS <- 'donor_pseudobulk_mean_cpm'
PLOT_THEME <- tcc_theme(13) + theme(
  axis.text=element_text(size=11), strip.text=element_text(size=12,face='bold'),
  legend.position='bottom', panel.spacing=grid::unit(1.0,'lines'))
rows <- list()
record <- function(name, stage, status, note='') {
  rows[[length(rows)+1L]] <<- data.table(stage=stage, plot=name, status=status, note=note)
}
save_plot <- function(p, name, stage, width=12.5, height=7.8) {
  filename <- file.path(OUT, paste0(name,'.png'))
  ggplot2::ggsave(filename, plot=p, width=width, height=height, units='in',
                  dpi=600, device='png', type='cairo', bg='white', limitsize=FALSE)
  ggplot2::ggsave(sub('[.]png$','.pdf',filename), plot=p, width=width,
                  height=height, units='in', device=grDevices::cairo_pdf,
                  bg='white', limitsize=FALSE)
  pdf <- sub('[.]png$','.pdf',filename)
  if (!file.exists(filename) || !file.exists(pdf) ||
      any(file.info(c(filename,pdf))$size <= 0)) {
    stop('PNG ou PDF ausente/vazio: ', name)
  }
  record(filename, stage, 'PASS', '600 dpi + PDF vetorial; tabelas historicas preservadas')
}
require_table <- function(path, cols) {
  if (!file.exists(path)) stop('Tabela historica obrigatoria ausente: ',path)
  dt <- fread(path)
  if (nrow(dt)==0L) stop('Tabela vazia: ',path)
  missing <- setdiff(cols, names(dt))
  if (length(missing)) stop('Colunas ausentes em ',path,': ',paste(missing,collapse=', '))
  dt
}
optional_table <- function(path, cols, label) {
  if (!file.exists(path)) {
    record(path,label,'SKIP','Tabela historica opcional ausente; nenhuma analise recalculada')
    return(NULL)
  }
  x <- fread(path)
  missing <- setdiff(cols,names(x))
  if (length(missing)) stop('Esquema inesperado em ',path,': ',paste(missing,collapse=', '))
  x
}
validate_fraction_table <- function(x, tag) {
  if (!setequal(unique(x$dataset),SETS)) stop(tag,': as quatro coortes nao estao completas')
  if (!setequal(unique(x$cell_type),TYPES)) stop(tag,': oito tipos celulares esperados')
  x[,`:=`(sample_id=as.character(sample_id),group=as.character(group),
           cell_type=as.character(cell_type))]
  if (anyNA(x$sample_id) || any(!nzchar(x$sample_id)) ||
      anyNA(x$proportion) || any(!is.finite(x$proportion)) ||
      any(x$proportion < -1e-8) || any(x$proportion > 1+1e-8)) {
    stop(tag,': IDs ou proporcoes invalidas')
  }
  if (anyDuplicated(x[,.(dataset,sample_id,cell_type)])) stop(tag,': pares duplicados')
  qc <- x[,.(n_types=.N, sum_p=sum(proportion), n_group=uniqueN(group)),
          by=.(dataset,sample_id)]
  if (any(qc$n_types!=8L) || any(abs(qc$sum_p-1)>1e-4) || any(qc$n_group!=1L)) {
    stop(tag,': fechamento de proporcoes/grupos por amostra invalido')
  }
  for (ds in SETS) {
    observed <- unique(x[dataset==ds,group])
    if (!setequal(observed,c('Control',unname(DISEASE[[ds]])))) {
      stop(tag,': rotulos de grupo inesperados em ',ds,': ',paste(observed,collapse=', '))
    }
  }
  invisible(TRUE)
}

p08e <- file.path(OLD,'08e_replicacao_orientador','08e_proportions_long_all.tsv')
p08g <- file.path(OLD,'08g_media_por_doador','08g_proportions_long_all.tsv')
e_all <- require_table(p08e,c('dataset','reference_mode','sample_id','group','cell_type','proportion'))
g_all <- require_table(p08g,c('dataset','reference_mode','sample_id','group','cell_type','proportion'))
main <- copy(e_all[reference_mode==MAIN])
sens <- copy(g_all[reference_mode==SENS])
validate_fraction_table(main,'08e pooled_counts principal')
validate_fraction_table(sens,'08g donor_pseudobulk_mean_cpm sensibilidade')

# Parear sem usar a posicao de coluna: IDs podem variar em outras fases.
paired <- merge(
  main[,.(dataset,sample_id,group,cell_type,pooled=proportion)],
  sens[,.(dataset,sample_id,group,cell_type,donor_mean=proportion)],
  by=c('dataset','sample_id','group','cell_type'),all=TRUE,sort=FALSE)
if (nrow(paired)!=nrow(main) || nrow(paired)!=nrow(sens) ||
    anyNA(paired$pooled) || anyNA(paired$donor_mean)) {
  stop('08e/08g: pares incompletos por dataset, amostra, grupo e tipo celular')
}

# Visual principal: 4 figuras por coorte (16 figuras).
for (ds in SETS) {
  d <- copy(main[dataset==ds])
  d[,pct:=100*proportion]
  d[,cell_type:=factor(cell_type,levels=TYPES)]
  case <- unname(DISEASE[[ds]])
  levels_group <- c('Control',case)
  data.table::set(d,j='group',value=factor(as.character(d[['group']]),levels=levels_group))
  colors <- tcc_group_colors(case)
  pre <- paste0('08e_',ds,'_')

  p1 <- ggplot(d,aes(x=group,y=pct,fill=group))+
    geom_boxplot(outlier.shape=NA,width=.58,alpha=.8,linewidth=.4)+
    geom_point(position=position_jitter(width=.12,height=0,seed=20261021L),
               alpha=.32,size=.8,color='#353535')+
    facet_wrap(~cell_type,ncol=4,scales='free_y')+
    scale_fill_manual(values=colors,drop=FALSE,labels=function(x) ifelse(x=='Control','Controle',x))+
    scale_x_discrete(labels=function(x) ifelse(x=='Control','Controle',x))+
    scale_y_continuous(expand=expansion(mult=c(.12,.22)))+
    coord_cartesian(clip='off')+
    labs(title=paste('dtangle 08e —',ds,'— proporções individuais'),
         subtitle='Principal: contagens agregadas, 100 marcadores automáticos. Eixos Y independentes',
         x='Grupo',y='Contribuição relativa estimada (%)',fill='Grupo')+
    PLOT_THEME+theme(axis.text.x=element_text(angle=18,hjust=1))
  save_plot(p1,paste0(pre,'boxplots'),'08e',14.5,9)

  avg <- d[,.(mean_pp=mean(pct)),by=.(group,cell_type)]
  sums <- avg[,.(sum_pp=sum(mean_pp),n_types=.N),by=group]
  if (any(abs(sums$sum_pp-100)>1e-4) || any(sums$n_types!=8L))
    stop('Media de proporcoes nao soma 100%: ',ds)
  p2 <- ggplot(avg,aes(x=group,y=mean_pp,fill=cell_type))+
    geom_col(width=.56,color='white',linewidth=.15)+
    scale_fill_manual(values=PLOT_PALETTES$cell,drop=FALSE)+
    scale_x_discrete(labels=function(x) ifelse(x=='Control','Controle',x))+
    scale_y_continuous(breaks=seq(0,100,25),expand=expansion(mult=c(0,.02)))+
    coord_cartesian(ylim=c(0,100))+
    labs(title=paste('dtangle 08e —',ds,'— composição média'),
         subtitle='Contribuição relativa de RNA estimada, não contagem absoluta de células',
         x='Grupo',y='Contribuição média (%)',fill='Tipo celular')+PLOT_THEME
  save_plot(p2,paste0(pre,'mean_composition'),'08e',11,7)

  variability <- d[,.(sd_pp=100*sd(proportion),
                      frac_zero=100*mean(proportion<=1e-10)),by=cell_type]
  p3 <- ggplot(variability,aes(x=cell_type,y=sd_pp,fill=cell_type))+
    geom_col(color='#282828',linewidth=.22,width=.72,show.legend=FALSE)+
    scale_fill_manual(values=PLOT_PALETTES$cell)+
    labs(title=paste('dtangle 08e —',ds,'— variabilidade'),
         subtitle='Desvio-padrão das proporções históricas, sem reestimação',
         x='Tipo celular',y='Desvio-padrão (pontos percentuais)')+PLOT_THEME
  save_plot(p3,paste0(pre,'variability'),'08e',11,7)

  p4 <- ggplot(variability,aes(x=cell_type,y=frac_zero,fill=cell_type))+
    geom_col(color='#282828',linewidth=.22,width=.72,show.legend=FALSE)+
    scale_fill_manual(values=PLOT_PALETTES$cell)+
    scale_y_continuous(breaks=seq(0,100,25),limits=c(0,100),
                       expand=expansion(mult=c(0,.03)))+
    labs(title=paste('dtangle 08e —',ds,'— estimativas próximas de zero'),
         subtitle='Limiar computacional: fração ≤ 10⁻¹⁰. Não implica ausência biológica.',
         x='Tipo celular',y='Amostras com fração ≤ 10⁻¹⁰ (%)')+PLOT_THEME
  if (all(is.finite(variability$frac_zero)) && all(variability$frac_zero == 0)) {
    p4 <- p4 + geom_text(aes(x=cell_type,y=0,label='0%'),vjust=-.6,size=3.5,inherit.aes=FALSE,show.legend=FALSE)
  }
  save_plot(p4,paste0(pre,'zero_fraction'),'08e',11,7)
}

paired[,diff_pp:=100*(donor_mean-pooled)]
paired[,cell_type:=factor(cell_type,levels=TYPES)]
cmp <- paired[,.(mean_diff_pp=mean(diff_pp),mae_pp=mean(abs(diff_pp))),
              by=.(dataset,cell_type)]
p5 <- ggplot(cmp,aes(x=cell_type,y=mean_diff_pp,fill=cell_type))+
  geom_hline(yintercept=0,linetype='dashed',color='#545454')+
  geom_col(color='#222222',linewidth=.18,show.legend=FALSE,width=.72)+
  facet_wrap(~dataset,ncol=2,scales='free_y')+
  scale_fill_manual(values=PLOT_PALETTES$cell)+
  labs(title='dtangle — diferença entre 08g e 08e por tipo celular',
       subtitle='08g: média por doador. 08e: contagens agregadas por tipo (principal)',
       x='Tipo celular',y='08g − 08e (pontos percentuais)')+PLOT_THEME
save_plot(p5,'08g_vs_08e_mean_difference','08g',14,9.2)

cors <- paired[,.(spearman=if (sd(pooled)<1e-12 || sd(donor_mean)<1e-12) NA_real_
                    else suppressWarnings(cor(pooled,donor_mean,method='spearman'))),
               by=.(dataset,cell_type)]
p6 <- ggplot(cors[!is.na(spearman)],aes(x=cell_type,y=spearman,fill=cell_type))+
  geom_col(color='#282828',linewidth=.18,show.legend=FALSE,width=.72)+
  facet_wrap(~dataset,ncol=2)+
  scale_fill_manual(values=PLOT_PALETTES$cell)+
  scale_y_continuous(limits=c(-1,1),breaks=seq(-1,1,.5),
                     expand=expansion(mult=c(0,.025)))+
  labs(title='dtangle — concordância de Spearman 08e × 08g',
       subtitle='Coeficiente por tipo celular, com amostras pareadas por ID',
       x='Tipo celular',y='Correlação de Spearman')+PLOT_THEME
save_plot(p6,'08g_vs_08e_spearman','08g',14,9)

p7 <- ggplot(cmp,aes(x=cell_type,y=mae_pp,fill=cell_type))+
  geom_col(color='#282828',linewidth=.18,show.legend=FALSE,width=.72)+
  facet_wrap(~dataset,ncol=2,scales='free_y')+
  scale_fill_manual(values=PLOT_PALETTES$cell)+
  labs(title='dtangle — diferença absoluta média 08e × 08g',
       subtitle='Distância entre configurações nas mesmas amostras, não erro perante uma verdade conhecida',
       x='Tipo celular',y='Diferença absoluta média (pontos percentuais)')+PLOT_THEME
save_plot(p7,'08g_vs_08e_absolute_difference','08g',14,9)

# Auditorias e comparacoes adicionais: opcional se os TSVs originais existirem.
other_e <- e_all[reference_mode=='mean_nucleus_cpm']
if (nrow(other_e)) {
  validate_fraction_table(copy(other_e),'08e mean_nucleus_cpm alternativa')
  src <- rbindlist(list(
    main[,.(dataset,reference_mode,cell_type,proportion)],
    other_e[,.(dataset,reference_mode,cell_type,proportion)]))
  m <- src[,.(mean_pct=100*mean(proportion)),by=.(dataset,reference_mode,cell_type)]
  m[,cell_type:=factor(cell_type,levels=TYPES)]
  p <- ggplot(m,aes(x=cell_type,y=mean_pct,fill=reference_mode))+
    geom_col(position=position_dodge(width=.75),width=.67,color='#303030',linewidth=.1)+
    facet_wrap(~dataset,ncol=2,scales='free_y')+
    scale_fill_manual(values=c(pooled_counts='#264653',mean_nucleus_cpm='#999999'),
      labels=c(pooled_counts='Contagens agregadas',mean_nucleus_cpm='Média do CPM por núcleo'))+
    labs(title='dtangle 08e — representações alternativas da referência',
         subtitle='Principal: contagens agregadas. Sensibilidade: média do CPM por núcleo',
         x='Tipo celular',y='Proporção média estimada (%)',fill='Representação')+PLOT_THEME
  save_plot(p,'08e_reference_modes','08e',15,9.6)
} else record('08e/mean_nucleus_cpm','08e','SKIP','Modo alternativo nao consta no historico')

h <- optional_table(file.path(OLD,'08h_comparacao_marcadores_orientador',
                      '08h_dtangle_top100_vs_08e_08g.tsv'),
                    c('dataset','cell_type','reference_mode','local_source','jaccard'), '08h')
if (!is.null(h) && nrow(h)) {
  h <- h[dataset %in% SETS & cell_type %in% TYPES &
         ((local_source=='08e' & reference_mode=='pooled_counts') |
          local_source=='08g')]
  if (nrow(h)) {
    h[,cell_type:=factor(cell_type,levels=TYPES)]
    h[,approach:=ifelse(local_source=='08e','08e (principal)','08g (sensibilidade)')]
    p <- ggplot(h,aes(x=cell_type,y=jaccard,fill=approach))+
      geom_col(position=position_dodge(width=.75),width=.66,
               color='#282828',linewidth=.16)+
      facet_wrap(~dataset,ncol=2)+
      scale_fill_manual(values=c('08e (principal)'='#264653',
                                 '08g (sensibilidade)'='#999999'))+
      scale_y_continuous(breaks=seq(0,1,.25),limits=c(0,1),
                         expand=expansion(mult=c(0,.02)))+
      labs(title='dtangle 08h — Jaccard dos marcadores top100',
           subtitle='Comparação com a lista do orientador em universos gênicos diferentes',
           x='Tipo celular',y='Índice de Jaccard',fill='Configuração')+PLOT_THEME
    save_plot(p,'08h_marker_jaccard','08h',14.5,9)
  } else record('08h_marker_jaccard','08h','SKIP','Nenhuma linha 08e pooled/08g apos filtragem')
}

c08 <- optional_table(file.path(OLD,'08c_sensitivity','08c_sensitivity_summary.tsv'),
                      c('dataset','condition','vascular_mean_percent'), '08c')
if (!is.null(c08)) {
  p <- ggplot(c08,aes(x=condition,y=vascular_mean_percent,fill=condition))+
    geom_col(color='#282828',linewidth=.16,width=.7,show.legend=FALSE)+
    facet_wrap(~dataset,ncol=2,scales='free_y')+
    scale_x_discrete(labels=REF_CONDITION_LABELS)+
    labs(title='dtangle 08c — sensibilidade à normalização da referência',
         subtitle='Variantes metodológicas. Não constituem validação externa',
         x='Configuração da referência',y='Fração vascular estimada (%)')+
    PLOT_THEME+theme(axis.text.x=element_text(angle=25,hjust=.85,vjust=1,size=10),
                     plot.margin=margin(12,25,18,48),panel.spacing=grid::unit(1.5,'lines'))
  save_plot(p,'08c_vascular_by_condition','08c',14,9.5)
}

d08 <- optional_table(file.path(OLD,'08d_synthetic_validation','08d_metrics_by_condition.tsv'),
                      c('marker_source','condition','mae_nucleus_pp'), '08d')
if (!is.null(d08)) {
  d08 <- d08[marker_source=='train_only']
  if (nrow(d08)) {
    p <- ggplot(d08,aes(x=condition,y=mae_nucleus_pp,fill=condition))+
      geom_col(color='#282828',linewidth=.16,width=.7,show.legend=FALSE)+
      scale_x_discrete(labels=REF_CONDITION_LABELS)+
      labs(title='dtangle 08d — erro na validação sintética',
           subtitle='Marcadores definidos somente no treino (referência Mathys)',
           x='Configuração',y='MAE da fração nuclear (pp)')+
      PLOT_THEME+theme(axis.text.x=element_text(angle=25,hjust=.85,vjust=1,size=10),
                       plot.margin=margin(12,25,18,40))
    save_plot(p,'08d_synthetic_mae','08d',12.5,8.5)
  } else record('08d_synthetic_mae','08d','SKIP','Nenhum registro train_only')
}

f08 <- optional_table(file.path(OLD,'08f_synthetic_validation','08f_metrics_global.tsv'),
                      c('reference_mode','mae_nucleus_pp'), '08f')
if (!is.null(f08)) {
  p <- ggplot(f08,aes(x=reference_mode,y=mae_nucleus_pp,fill=reference_mode))+
    geom_col(color='#282828',linewidth=.16,width=.66,show.legend=FALSE)+
    scale_x_discrete(labels=c(pooled_counts='Contagens agregadas',mean_nucleus_cpm='Média do CPM por núcleo'))+
    labs(title='dtangle 08f — erro na validação sintética por doador',
         subtitle='MAE de frações nucleares em misturas sintéticas, não em bulk real',
         x='Representação da referência',y='MAE nuclear (pp)')+
    PLOT_THEME+theme(axis.text.x=element_text(angle=22,hjust=1))
  save_plot(p,'08f_synthetic_mae','08f',12.5,7.8)
}

manifest <- rbindlist(rows,fill=TRUE)
mandatory <- manifest[status=='PASS' & stage %in% c('08e','08g'), .N]
if (mandatory < 19L) stop('Esperadas pelo menos 19 figuras obrigatorias de 08e/08g; obtidas ',mandatory)
if (any(manifest$status=='FAIL')) stop('Alguma figura falhou')
# Somente neste ponto produzir o manifesto que o Snakemake rastreia.
fwrite(manifest,file.path(OUT,'08_figure_manifest.tsv'),sep='\t',na='NA')
fwrite(cmp,file.path(OUT,'08_paired_method_differences_from_historical_tables.tsv'),sep='\t',na='NA')
cat('dtangle: ',sum(manifest$status=='PASS'),'figuras PNG/PDF; ',
    sum(manifest$status=='SKIP'),' auditorias opcionais ausentes.\n',sep='')
cat('Principal: 08e pooled_counts; sensibilidade: 08g donor_pseudobulk_mean_cpm.\n')
