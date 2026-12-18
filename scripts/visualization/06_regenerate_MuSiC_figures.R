#!/usr/bin/env Rscript
# Recria figuras de auditorias 06c--06g a partir de TSVs existentes.
# NAO executa MuSiC, MuSiC2, NNLS ou simulacoes; NAO modifica tabelas originais.
# Execute da raiz do repositorio, depois de revisar os status das analises.

for (p in c('data.table','ggplot2')) {
  if (!requireNamespace(p, quietly=TRUE)) stop('Pacote ausente: ', p)
}
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
source('scripts/visualization/00_plot_style.R')
ROOT <- file.path('results','deconvolution')
OUT <- file.path('results','phase02','MuSiC','figures')
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

METHOD_COLORS <- c(MuSiC='#168C83', MuSiC2=unname(PLOT_PALETTES$method[['MuSiC2']]),
                   MuSiC_weighted='#168C83',NNLS_unweighted='#8F6BC7')
MARKER_COLORS <- c(top100='#587A68',top300='#BA893D',top500='#756E9B')
SETTING_COLORS <- c('top300 / MuSiC_weighted'='#168C83',
                    'allgenes / MuSiC_weighted'='#577A63',
                    'top300 / NNLS_unweighted'='#8F6BC7',
                    'allgenes / NNLS_unweighted'='#B5708B')
CONDITION_COLORS <- c(Control='#656565',PLOT_PALETTES$disease)
STAGES <- list()
# Tradução exclusiva da camada de apresentação.
label_music_config <- function(x) {
  x <- gsub('allgenes', 'Todos os genes', x, fixed=TRUE)
  x <- gsub('MuSiC_weighted', 'MuSiC ponderado', x, fixed=TRUE)
  x <- gsub('NNLS_unweighted', 'NNLS não ponderado', x, fixed=TRUE)
  x <- gsub('top300_train_only', 'Top300 (treino)', x, fixed=TRUE)
  x
}
label_music_scenario <- function(x) {
  labels <- c(baseline='Cenário basal', composition_only='Só composição',
              expression_only='Só expressão', both='Composição e expressão')
  out <- unname(labels[as.character(x)])
  out[is.na(out)] <- as.character(x)[is.na(out)]
  out
}

read_stage <- function(stage, filename, mandatory_cols) {
  path <- file.path(ROOT,stage,filename)
  if (!file.exists(path)) {
    cat('SKIP: ausente: ',path,'\n',sep='')
    return(NULL)
  }
  x <- data.table::fread(path,na.strings=c('NA',''))
  missing <- setdiff(mandatory_cols,names(x))
  if(length(missing)) stop('Arquivo ',path,' sem colunas: ',paste(missing,collapse=', '))
  x
}

save_figure <- function(section,filename,plot,width=12,height=7.5) {
  dest <- file.path(OUT,section)
  dir.create(dest,showWarnings=FALSE,recursive=TRUE)
  path <- file.path(dest,filename)
  tcc_ggsave(path,plot=plot,width=width,height=height)
  pdf_path <- tcc_pdf_sidecar(path)
  if (!file.exists(path) || !file.exists(pdf_path) ||
      file.info(path)$size == 0 || file.info(pdf_path)$size == 0) {
    stop('PNG/PDF nao gerados: ',path)
  }
  STAGES[[length(STAGES)+1L]] <<- data.table(
    section=section,png=path,pdf=pdf_path,bytes_png=file.info(path)$size,
    bytes_pdf=file.info(pdf_path)$size,status='PASS')
  cat('PASS: ',path,' + PDF\n',sep='')
}

theme_music <- function(base=13) {
  tcc_theme(base_size=base) +
    theme(legend.position='bottom',strip.text=element_text(face='bold'),
          axis.text.x=element_text(angle=30,hjust=1))
}

# 06c: MuSiC convencional versus a etapa iterativa MuSiC2.
a <- read_stage('MuSiC_Audit','06c_celltype_summary_all.tsv',
                c('dataset','reference_version','group','cell_type',
                  'music_zero_fraction','music2_zero_fraction'))
if (!is.null(a)) {
  z <- a[cell_type %in% c('In','Opc')]
  z <- data.table::melt(z,
    id.vars=c('dataset','reference_version','group','cell_type'),
    measure.vars=c('music_zero_fraction','music2_zero_fraction'),
    variable.name='method',value.name='zero_fraction')
  z[,method:=ifelse(method=='music_zero_fraction','MuSiC','MuSiC2')]
  z[,condition:=paste(dataset,reference_version,ifelse(group=='Control','Controle',group),sep=' / ')]
  p <- ggplot(z,aes(x=condition,y=100*zero_fraction,fill=method)) +
    geom_col(position=position_dodge(width=.8),width=.7) +
    scale_fill_manual(values=METHOD_COLORS) +
    coord_flip() + facet_wrap(~cell_type,ncol=2) +
    labs(title='MuSiC e MuSiC2: estimativas exatamente zero',
         x='Coorte / referência / grupo',y='Estimativas iguais a zero (%)',fill='Método',
         caption='Auditoria de In/Opc. Zero estimado não significa ausência celular.') +
    theme_music()
  save_figure('06c','06c_zero_fraction_MuSiC_vs_MuSiC2.png',p,13,7.8)
}
b <- read_stage('MuSiC_Audit','06c_comparison_long_all.tsv',
                c('dataset','reference_version','cell_type','group','music','music2'))
if (!is.null(b)) {
  for(ds in sort(unique(as.character(b$dataset)))) {
    dt <- b[dataset==ds & reference_version=='main24']
    if(!nrow(dt)) next
    p <- ggplot(dt,aes(x=100*music,y=100*music2,colour=group)) +
      geom_abline(intercept=0,slope=1,linetype='dashed',colour='#64748B') +
      geom_point(alpha=.50,size=1.2) +
      facet_wrap(~cell_type,scales='free',ncol=4) +
      scale_colour_manual(values=CONDITION_COLORS,labels=function(x) ifelse(x=='Control','Controle',x)) +
      labs(title=paste('Concordância MuSiC versus MuSiC2 —',ds),
           x='MuSiC convencional (%)',y='MuSiC2 (%)',colour='Grupo',
           caption='Comparações pareadas com eixos livres por tipo celular.') + theme_music()
    save_figure('06c',paste0('06c_concordance_',ds,'.png'),p,14,8.5)
  }
}

# 06d: Sensibilidade ao conjunto de marcadores.
a <- read_stage('MuSiC_Marker_Sensitivity','06d_celltype_summary.tsv',
                c('dataset','marker_set','cell_type','fraction_zero'))
if(!is.null(a)) {
  dt <- a[cell_type %in% c('Ex','In','Oli','Opc')]
  dt[,marker_set:=factor(marker_set,levels=c('top100','top300','top500'))]
  p <- ggplot(dt,aes(x=marker_set,y=100*fraction_zero,fill=marker_set)) +
    geom_col(width=.73) + facet_grid(cell_type~dataset) +
    scale_fill_manual(values=MARKER_COLORS,drop=FALSE) +
    scale_y_continuous(limits=c(0,100)) +
    labs(title='MuSiC: zeros por painel de marcadores',
         x='Painel de marcadores',y='Estimativas exatamente zero (%)',fill='Marcadores',
         caption='Apenas controles. Sensibilidade do algoritmo, não acurácia externa.') +
    theme_music(12)
  save_figure('06d','06d_marker_sensitivity.png',p,14.5,10)
}

# 06e: Comparacao gene-set / ponderacao — resumo independente da inferencia.
a <- read_stage('MuSiC_FullGene_Audit','06e_summary_by_dataset_celltype.tsv',
                c('dataset','gene_set','method','cell_type','fraction_zero','mean_proportion'))
if(!is.null(a)) {
  a[,condition:=paste(gene_set,method,sep=' / ')]
  a[,condition:=factor(condition,levels=names(SETTING_COLORS))]
  p <- ggplot(a,aes(x=condition,y=100*fraction_zero,fill=condition)) +
    geom_col(width=.74) + facet_grid(cell_type~dataset) +
    scale_fill_manual(values=SETTING_COLORS,drop=FALSE,guide='none') +
    scale_x_discrete(labels=label_music_config) +
    scale_y_continuous(limits=c(0,100)) +
    labs(title='MuSiC/NNLS: zeros por seleção de genes',
         x='Genes / estimador',y='Estimativas exatamente zero (%)',
         caption='Comparação metodológica entre controles, sem validação externa.') +
    theme_music(11) + theme(axis.text.x=element_text(angle=55,hjust=1,size=8))
  save_figure('06e','06e_zero_fraction.png',p,16,13)
  dt <- a[cell_type %in% c('Ex','In','Oli','Opc')]
  p2 <- ggplot(dt,aes(x=condition,y=100*mean_proportion,fill=condition)) +
    geom_col(width=.7) + facet_grid(cell_type~dataset,scales='free_y') +
    scale_fill_manual(values=SETTING_COLORS,guide='none') +
    scale_x_discrete(labels=label_music_config) +
    labs(title='MuSiC/NNLS: composição média por configuração',
         x='Genes / estimador',y='Proporção média estimada (%)',
         caption='Escalas Y independentes. Não equivale à validação de exatidão.') +
    theme_music(11)+theme(axis.text.x=element_text(angle=55,hjust=1,size=8))
  save_figure('06e','06e_mean_proportion.png',p2,15,11)
}

# 06f: pseudobulks leave-one-donor-out (testes com referencia interna).
a <- read_stage('MuSiC_Synthetic_Validation','06f_metrics_by_type.tsv',
                c('cell_type','gene_set','method','mean_absolute_error_pp'))
if(!is.null(a)) {
  p <- ggplot(a,aes(x=cell_type,y=mean_absolute_error_pp,fill=method)) +
    geom_col(position=position_dodge(width=.8),width=.7) +
    facet_wrap(~gene_set, labeller=labeller(gene_set=label_music_config)) +
    scale_fill_manual(values=METHOD_COLORS,labels=label_music_config) +
    labs(title='MuSiC: erro absoluto nas misturas sintéticas',
         x='Tipo celular',y='Erro absoluto médio (pontos percentuais)',fill='Método',
         caption='Validação interna derivada da referência. Não demonstra precisão em bulk real.') +
    theme_music()
  save_figure('06f','06f_synthetic_mae.png',p,12,7.5)
}
b <- read_stage('MuSiC_Synthetic_Validation','06f_proportions_long.tsv',
                c('true_fraction','estimated_fraction','method','cell_type','gene_set'))
if(!is.null(b)) {
  p <- ggplot(b,aes(x=100*true_fraction,y=100*estimated_fraction,colour=method)) +
    geom_abline(slope=1,intercept=0,linetype='dashed',colour='#64748B') +
    geom_point(alpha=.55,size=1.25) +
    facet_grid(cell_type~gene_set,scales='free',labeller=labeller(gene_set=label_music_config)) +
    scale_colour_manual(values=METHOD_COLORS,labels=label_music_config) +
    labs(title='MuSiC: fração verdadeira versus estimada',
         x='Fração verdadeira na mistura sintética (%)',
         y='Fração estimada (%)',colour='Método',
         caption='Misturas de doadores de referência, não dados bulk externos.') +
    theme_music(11)
  save_figure('06f','06f_true_vs_estimated.png',p,14,12)
}

# 06g: MAE de MuSiC vs MuSiC2, sem repetir o procedimento iterativo.
for(mode in c('full')) {
  path <- file.path(ROOT,'MuSiC2_Synthetic_Validation_06g',mode,
                    '06g_summary_by_scenario.tsv')
  if(!file.exists(path)) {
    cat('SKIP: 06g sem tabela consolidada em ',path,'\n',sep='')
    next
  }
  dt <- fread(path,na.strings=c('NA',''))
  req <- c('cell_type','gene_set','scenario','group','method','MAE_nuclear_pp')
  if(length(setdiff(req,names(dt)))) stop('06g_summary_by_scenario sem: ',
                                      paste(setdiff(req,names(dt)),collapse=', '))
  dt <- dt[tolower(as.character(group))=='case']
  if(!nrow(dt)) dt <- fread(path)[tolower(as.character(group))=='control']
  if(!nrow(dt)) {
    cat('SKIP: 06g sem grupo de casos reconhecido.\n')
    next
  }
  dt[,scenario:=factor(scenario,levels=c('baseline','composition_only',
                                        'expression_only','both'))]
  p <- ggplot(dt,aes(x=cell_type,y=MAE_nuclear_pp,fill=method)) +
    geom_col(position=position_dodge(width=.8),width=.72) +
    facet_grid(scenario~gene_set,labeller=labeller(scenario=label_music_scenario,gene_set=label_music_config)) +
    scale_fill_manual(values=METHOD_COLORS) +
    labs(title='Auditoria sintética MuSiC versus MuSiC2',
         subtitle='Erro absoluto médio em relação à composição nuclear simulada',
         x='Tipo celular',y='Erro absoluto médio (pontos percentuais)',fill='Método',
         caption='MAE agregado por cenário. Não generalizar para RNA-seq bulk real.') +
    theme_music(11) + theme(axis.text.x=element_text(angle=35,hjust=1))
  save_figure('06g','06g_mae_by_scenario.png',p,15,10)
}

manifest <- if(length(STAGES)) rbindlist(STAGES,use.names=TRUE,fill=TRUE) else
  data.table(section=character(),png=character(),pdf=character(),
             bytes_png=numeric(),bytes_pdf=numeric(),status=character())
fwrite(manifest,file.path(OUT,'06_visual_manifest.tsv'),sep='\t')
cat('\nFiguras exportadas: ',nrow(manifest),
    ' em ',OUT,'; arquivos numericos de auditoria preservados.\n',sep='')
if(!nrow(manifest)) stop('Nenhuma figura produzida: confira os resultados legados.')
