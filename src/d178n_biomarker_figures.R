options(stringsAsFactors=F)
if(interactive())  setwd('~/d/sci/src/d178n_biomarkers')
library(tidyverse)
library(openxlsx)
library(janitor)
# BiocManager::install('EmpiricalBrownsMethod')
# BiocManager::install("limma")
# library(EmpiricalBrownsMethod)
library(limma)
library(googlesheets4)
library(beeswarm)
library(pROC)
library(digest)
select= dplyr::select



## FUNCTIONS ####

tell_user = function(...) { cat(file=stderr(), paste(list(...),collapse='',sep='')); flush.console() }

clipdist = function(x, minx, maxx) {
  return (pmin(maxx,pmax(minx,x)))
}

clipsym = function(x, absx) {
  return (pmin(absx, pmax(-absx, x)))
}

safe_t_test = function(x, y) {
  if (length(x) > 1 & length(y) > 1) return (t.test(x,y))
  else return (list(p.value=1, estimate=mean(x)/mean(y)))
}

percent = function(x, digits=0, signed=F) gsub(' ','',paste0(ifelse(x > 0 & signed, '+', ''),formatC(100*x,format='f',digits=digits),'%'))

upper = function(x, ci=0.95) { 
  alpha = 1 - ci
  sds = qnorm(1-alpha/2)
  mean(x, na.rm=T) + sds*sd(x, na.rm=T)/sqrt(sum(!is.na(x)))
}
lower = function(x, ci=0.95) { 
  alpha = 1 - ci
  sds = qnorm(1-alpha/2)
  mean(x, na.rm=T) - sds*sd(x, na.rm=T)/sqrt(sum(!is.na(x)))
}

alpha = function(rgb_hexcolor, proportion) {
  hex_proportion = sprintf("%02x",round(proportion*255))
  rgba = paste(rgb_hexcolor,hex_proportion,sep='')
  return (rgba)
}

ci_alpha = 0.35 # degree of transparency for shading confidence intervals in plot


## SUPPLEMENT ####
# Source-data tables for the supplement. Written to display_items/supplement.xlsx (one sheet per table,
# plus a Contents sheet) and display_items/data-sNN.tsv. No sample identifiers (hexid etc.) are ever included.
supplement_path = 'display_items/supplement.xlsx'
supplement = createWorkbook()
supplement_directory = tibble(name=character(0), title=character(0))
unlink(list.files('display_items', pattern='^data-s[0-9]+\\.tsv$', full.names=TRUE)) # numbering is rebuilt each run

write_supp_table = function(tbl, title='') {
  stopifnot(!any(c('hexid','label','indiv','human_id') %in% names(tbl)))
  table_number = length(names(supplement)) + 1
  table_name = paste0('s', formatC(table_number, width=2, flag='0'))
  addWorksheet(supplement, table_name)
  writeData(supplement, table_name, tbl, headerStyle=createStyle(textDecoration='Bold'), withFilter=TRUE)
  freezePane(supplement, table_name, firstRow=TRUE)
  write_tsv(tbl, paste0('display_items/data-', table_name, '.tsv'), na='')
  supplement_directory <<- supplement_directory %>% add_row(name=table_name, title=title)
}

save_supplement = function() {
  # Contents sheet goes first
  addWorksheet(supplement, 'contents')
  writeData(supplement, 'contents', supplement_directory, headerStyle=createStyle(textDecoration='Bold'))
  setColWidths(supplement, 'contents', cols=1:2, widths=c(8,120))
  worksheetOrder(supplement) = c(length(names(supplement)), seq_len(length(names(supplement)) - 1))
  activeSheet(supplement) = 'contents' # open on the contents sheet
  saveWorkbook(supplement, supplement_path, overwrite=TRUE)
  write_tsv(supplement_directory, 'display_items/supplement_contents.tsv', na='')
}

fig_no = 0 # set at the start of each figure block
panel_label = function(offset=0) paste0('Figure ', fig_no, LETTERS[panel + offset])
sample_cols = c('gene','group','subgroup','codon129','fluid','analyte','shaprp_rtquic','timepoint_h','replicate')

# individual-level source data (sorted so row order carries no identity) and group-level summary
supp_scatter = function(samples, smry, by, value_col, desc, label=panel_label(), individual=TRUE) {
  samples %>%
    select(any_of(sample_cols), all_of(value_col), any_of('renormed')) %>%
    arrange(.data[[by]], .data[[value_col]]) -> s_tbl
  smry %>%
    select(-any_of(c('x','color'))) %>%
    left_join(count(samples, .data[[by]], name='n'), by=by) %>%
    relocate(n, .after=all_of(by)) -> g_tbl
  if (individual) write_supp_table(s_tbl, paste0(desc, ': individual values (', label, ').'))
  write_supp_table(g_tbl, paste0(desc, ': group mean and 95% CI (', label, ').'))
}

supp_roc = function(roc_obj, desc, label=panel_label()) {
  curve = tibble(threshold = roc_obj$thresholds, specificity = roc_obj$specificities, sensitivity = roc_obj$sensitivities) %>%
    filter(is.finite(threshold)) %>% arrange(desc(specificity), sensitivity)
  ci = as.numeric(ci.auc(roc_obj))
  smry = tibble(auc = ci[2], auc_lower95 = ci[1], auc_upper95 = ci[3],
                n_cases = length(roc_obj$cases), n_controls = length(roc_obj$controls))
  write_supp_table(curve, paste0(desc, ': ROC curve points (', label, ').'))
  write_supp_table(smry, paste0(desc, ': AUC with DeLong 95% CI (', label, ').'))
}

# Secret salt for the anonymous numbering below. Lives in ignore/ (git-ignored), never in the repo.
# Create it once with: dir.create('ignore'); writeLines(paste(as.character(openssl::rand_bytes(32)), collapse=''), 'ignore/salt.txt')
# (or any long random string). Without it the numbering cannot be reproduced or reversed.
salt_path = 'ignore/salt.txt'
if (!file.exists(salt_path)) stop('Missing ', salt_path, ': create it with a long random string (see comment above anon_index)')
anon_salt = trimws(paste(readLines(salt_path, warn=FALSE), collapse=''))
if (nchar(anon_salt) < 32) stop(salt_path, ' must contain at least 32 characters')

# random 1..n labels for the distinct values of x, different in every table (table_key is any distinct label
# per table). Labels are the rank of a keyed hash (HMAC-SHA256) of each value, so they do not depend on row order
# and cannot be reproduced or reversed without the salt. Does not touch the RNG.
anon_index = function(x, table_key) {
  ids = unique(x)
  h = vapply(as.character(ids), function(id) digest::hmac(paste(anon_salt, table_key), id, 'sha256'), character(1))
  rank(h, ties.method='first')[match(x, ids)]
}

wilcox_rows = list()
wilcox_supp = function(x, y, name) { # runs, prints and records a two-sided Wilcoxon rank-sum test
  x = x[!is.na(x)]; y = y[!is.na(y)]
  w = wilcox.test(x, y)
  print(w)
  wilcox_rows[[length(wilcox_rows) + 1]] <<- tibble(comparison=name, n_1=length(x), n_2=length(y),
    median_1=median(x), median_2=median(y), W=unname(w$statistic), p_value=w$p.value)
  invisible(w)
}
write_wilcox_table = function(desc) {
  write_supp_table(bind_rows(wilcox_rows), desc)
  wilcox_rows <<- list()
}


## DATA ####

tmt = read_tsv('data/analytic/tmt_peptide_combined.tsv', col_types=cols())
plexes = read_tsv('data/analytic/tmt_plex.tsv', col_types=cols(hexid=col_character()))

# Per-sample metadata (group, subgroup, codon129, years_from_onset). Assay tables carry only
# hexid + disp_years_on, which together identify a sample (disp_years_on is blank for
# single-sample cohorts, where hexid alone is unique).
indiv_meta = read_tsv('data/indiv_metadata.tsv', col_types=cols(hexid=col_character()))
stopifnot(!any(duplicated(indiv_meta[,c('hexid','disp_years_on')])))

add_meta = function(tbl) {
  out = inner_join(tbl, indiv_meta, by=c('hexid','disp_years_on'))
  stopifnot(nrow(out) == nrow(tbl)) # every assay row must have metadata
  out
}

# ELLA data: one long table of CSF UCHL1, CSF NfL, and plasma NfL.
# Subgroup (cis-129M vs. 129V) is only meaningful for symptomatic D178N; blank it otherwise.
ellas = read_tsv('data/analytic/ellas.tsv', col_types=cols(hexid=col_character())) %>%
  add_meta() %>%
  mutate(subgroup = ifelse(group=='D178Nsymp', subgroup, NA_character_)) %>%
  group_by(fluid, analyte, hexid) %>%
  mutate(sample_no = ifelse(is.na(disp_years_on), 1, rank(disp_years_on))) %>%
  ungroup()

uchl1_ella = ellas %>% filter(analyte=='UCHL1' & fluid=='CSF') %>% rename(uchl1 = conc)
nfl_ella = ellas %>% filter(analyte=='NfL' & fluid=='CSF') %>% rename(csf_nfl = conc)
plasma_nfl = ellas %>% filter(analyte=='NfL' & fluid=='plasma') %>% rename(plasma_nfl = conc)

epquic = read_tsv('data/analytic/epquic.tsv', col_types=cols(hexid=col_character())) %>%
  add_meta()

tmt %>%
  distinct(gene, peptide_sequence) %>%
  summarize(n())

# display names, colors and x positions (written by d178n_export_data.R)
plot_params = read_tsv('data/analytic/plot_params.tsv', col_types=cols()) %>%
  mutate(disp = gsub('\\n','\n',disp,fixed=TRUE))

meta = plot_params %>% filter(level=='group') %>% select(group=name, disp, color, x)
submeta = plot_params %>% filter(level=='subgroup') %>% select(subgroup=name, disp, color, x)

# major (powers of 10) and minor (1-9 x power of 10) tick positions for a log axis
log_ticks = function(ylims) {
  ks = floor(log10(ylims[1])):ceiling(log10(ylims[2]))
  minor = as.vector(outer(1:9, 10^ks))
  major = (10^ks)[10^ks >= ylims[1] & 10^ks <= ylims[2]]
  # label only powers of 10 when the range is wide; add 2x and 5x when it is narrow
  labeled = if (diff(log10(ylims)) > 2) major else sort(as.vector(outer(c(1,2,5), 10^ks)))
  labeled = labeled[labeled >= ylims[1] & labeled <= ylims[2]]
  list(minor = minor[minor >= ylims[1] & minor <= ylims[2]],
       major = major,
       labeled = labeled)
}


# Two side-by-side panels sharing one y axis (% change from each person's first sample):
#  left  = carriers and controls who did not convert, by years from baseline
#  right = converters, by years from onset
# Uses the global panel counter for letters (takes two panel slots).
plot_biom_delta = function(tbl, value_col, title) {
  
  tbl %>%
    rename(value = all_of(value_col)) %>%
    filter(!is.na(disp_years_on) & !is.na(value)) %>%
    arrange(hexid, disp_years_on) %>%
    group_by(hexid) %>%
    mutate(change = value / value[1],
           n_samples = n(),
           converter = any(!is.na(years_from_onset))) %>%
    ungroup() %>%
    inner_join(meta %>% select(group, color), by='group') -> d_all # every longitudinal-cohort sample, including individuals with just one
  
  # the plots and CVs use only individuals with >= 2 samples; the supplement tables below keep everyone
  d = d_all %>% filter(n_samples > 1)
  
  nonconv = d %>% filter(!converter)
  conv = d %>% filter(converter)
  
  ylims = c(0.25, 5) # -75% to +400%
  if (min(d$change) < ylims[1] | max(d$change) > ylims[2]) warning('points outside y axis range in ', title)
  ticks = log_ticks(ylims)
  # labeled y ticks, as fold change vs. baseline (shown as % change)
  ylabs = c(.25,.5,1,2,5) # -75%, -50%, 0%, +100%, +400%
  ylabs = ylabs[ylabs >= ylims[1] & ylabs <= ylims[2]]
  
  nonconv %>%
    group_by(hexid) %>%
    summarize(.groups='drop', cv = sd(value)/mean(value)) -> cvs
  
  # supplement: per-sample values (individuals numbered anonymously within this table) and summaries
  p0 = panel
  d_all %>%
    mutate(individual = anon_index(hexid, table_key=paste('delta', fig_no, panel))) %>%
    arrange(individual, disp_years_on) %>%
    mutate(disp_years_on = round(disp_years_on, 1), years_from_onset = round(years_from_onset, 1)) %>%
    select(individual, group, subgroup, converter, disp_years_on, years_from_onset, value, change) %>%
    rename(!!value_col := value, fold_change_vs_first_sample = change) -> d_supp
  write_supp_table(d_supp %>% filter(!converter) %>% select(-converter, -years_from_onset),
                   paste0(title, ' in non-converters, individual samples, including individuals with only one sample (', panel_label(0), '). disp_years_on = obfuscated years from first sample.'))
  write_supp_table(d_supp %>% filter(converter) %>% select(-converter),
                   paste0(title, ' in converters, individual samples (', panel_label(1), ').'))
  write_supp_table(bind_rows(
      nonconv %>% summarize(panel = panel_label(0), population = 'non-converters', n_individuals = n_distinct(hexid), n_samples = n(),
                            mean_within_person_cv = mean(cvs$cv, na.rm=TRUE)),
      conv %>% summarize(panel = panel_label(1), population = 'converters', n_individuals = n_distinct(hexid), n_samples = n(),
                         mean_within_person_cv = NA_real_)),
    paste0(title, ' longitudinal summary (', panel_label(0), '-', LETTERS[panel + 1], ').'))
  
  ### left: years from baseline ####
  xlims = c(-0.25, ceiling(max(nonconv$disp_years_on)) + 0.5)
  par(mar=c(4,5,3,0.5))
  plot(NA, NA, xlim=xlims, ylim=ylims, axes=F, ann=F, xaxs='i', yaxs='i', log='y')
  axis(side=1, at=xlims, labels=NA, lwd.ticks=0)
  axis(side=1, at=seq(0, floor(xlims[2]), 0.5), tck=-0.025, labels=NA)
  axis(side=1, at=0:floor(xlims[2]), tck=-0.05)
  mtext(side=1, line=2.5, text='years from baseline', cex=0.8)
  axis(side=2, at=ylims, labels=NA, lwd.ticks=0)
  axis(side=2, at=ticks$minor, tck=-0.025, labels=NA)
  axis(side=2, at=ticks$major, tck=-0.05, labels=NA)
  axis(side=2, at=ylabs, tck=-0.05, labels=NA)
  axis(side=2, at=ylabs, labels=percent(ylabs - 1, signed=TRUE), las=2, lwd=0, cex.axis=0.7)
  mtext(side=2, line=3.5, text='% change from baseline', cex=0.65)
  abline(h=1, lty=3, lwd=0.5)
  for (this_hexid in unique(nonconv$hexid)) {
    subs = nonconv %>% filter(hexid==this_hexid)
    points(x=subs$disp_years_on, y=subs$change, type='l', lwd=0.75, col=subs$color)
    points(x=subs$disp_years_on, y=subs$change, pch=20, col=subs$color)
  }
  mtext(side=3, line=1, text=title, cex=0.8)
  mtext(side=3, line=0, text=paste0('Mean CV = ',percent(mean(cvs$cv, na.rm=T),digits=1)), cex=0.7)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.4, line = 0); panel <<- panel + 1
  
  ### right: converters, years from onset ####
  xlims = c(floor(min(conv$years_from_onset)) - 0.5, 0.5)
  par(mar=c(4,0.5,3,1))
  plot(NA, NA, xlim=xlims, ylim=ylims, axes=F, ann=F, xaxs='i', yaxs='i', log='y')
  axis(side=1, at=xlims, labels=NA, lwd.ticks=0)
  axis(side=1, at=ceiling(xlims[1]):0, tck=-0.05)
  mtext(side=1, line=2.5, text='years from onset', cex=0.8)
  axis(side=2, at=ylims, labels=NA, lwd.ticks=0)
  axis(side=2, at=ticks$minor, tck=-0.025, labels=NA)
  axis(side=2, at=ticks$major, tck=-0.05, labels=NA)
  abline(h=1, lty=3, lwd=0.5)
  abline(v=0, col='red', lwd=0.5)
  mtext(side=3, line=0.1, cex=0.5, col='red', at=0, text='onset', font=3)
  for (this_hexid in unique(conv$hexid)) {
    subs = conv %>% filter(hexid==this_hexid)
    points(x=subs$years_from_onset, y=subs$change, type='l', lwd=2, col=subs$color)
    points(x=subs$years_from_onset, y=subs$change, pch=19, col=subs$color)
  }
  mtext(side=3, line=1, text='converters', cex=0.8)
  mtext(side=3, line=0, text=paste0('n = ',length(unique(conv$hexid))), cex=0.7)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = 0, line = 0); panel <<- panel + 1
}


## ANALYSIS ####

min_intensity = min(tmt$sumauc[tmt$sumauc > 0]) # 0.000779152, the lowest non-zero value in first two runs

peps_rich = tmt %>%
  inner_join(plexes, by='label') %>%
  select(-run) %>%
  mutate(intensity = pmax(sumauc,min_intensity)) %>% 
  group_by(gene, peptide_sequence, plex) %>%
  mutate(r2b = intensity / intensity[group=='DBRIDGE']) %>%
  ungroup()
  

peps_rich %>%
  group_by(plex, gene, label, group, subgroup) %>%
  summarize(.groups='keep', 
            n_peps = n(), 
            normed = exp(mean(log(r2b)))) %>%
  ungroup() -> gby_gene

# de-identified copy of the peptide-level table for the supplement
peps_rich_deid = peps_rich %>% select(-hexid)

gby_gene %>%
  filter(group != 'DBRIDGE') %>%
  filter(!is.na(gene)) %>%
  select(gene, label, normed) %>%
  pivot_wider(names_from = label, values_from = normed) -> gby_gene_wide

gby_gene_wide %>%
  select(-gene) %>%
  as.matrix() -> mat

rownames(mat) = gby_gene_wide$gene

mat_row_names = rownames(mat)
mat_col_names = colnames(mat)

plexes %>%
  filter(label %in% mat_col_names) %>%
  as.data.frame() -> meta_for_limma

rownames(meta_for_limma) = meta_for_limma$label

meta_for_limma = meta_for_limma[mat_col_names,]

# check that they match
identical(meta_for_limma$label, colnames(mat))


comparisons = tribble(
  ~reference, ~test,
  'npRPD','D178Nsymp',
  'healthycontrol','D178Nsymp',
  'healthyD178N','D178Nsymp',
  'allother','D178Nsymp',
  'D178N-129V','D178N-129M'
) %>%
  mutate(comparison = paste0(reference,'_',test))

limmacano_combined = NULL

for (i in 1:nrow(comparisons)) {
  
  groups_to_compare = c(comparisons$reference[i], comparisons$test[i])
  
  if (comparisons$reference[i] == 'allother') {
    mat_subs = mat
    mat_row_names = rownames(mat_subs)
    mat_col_names = colnames(mat_subs)
    meta_for_limma_subs = meta_for_limma
    meta_for_limma_subs$group[meta_for_limma_subs$group != 'D178Nsymp'] = 'allother'
    rownames(meta_for_limma_subs) = meta_for_limma_subs$label
    meta_for_limma_subs = meta_for_limma[mat_col_names,]
  } else if (grepl('129',comparisons$reference[i])) {
    mat_subs = mat[,!is.na(meta_for_limma$subgroup)]
    mat_row_names = rownames(mat_subs)
    mat_col_names = colnames(mat_subs)
    meta_for_limma %>%
      filter(!is.na(subgroup)) %>%
      mutate(group=subgroup) %>%
      as.data.frame() -> meta_for_limma_subs
    rownames(meta_for_limma_subs) = meta_for_limma_subs$label
    meta_for_limma_subs = meta_for_limma_subs[mat_col_names,]
  } else {
    mat_subs = mat[,meta_for_limma$group %in% groups_to_compare] 
    mat_row_names = rownames(mat_subs)
    mat_col_names = colnames(mat_subs)
    meta_for_limma %>%
      filter(label %in% mat_col_names) %>%
      filter(group %in% groups_to_compare) %>%
      as.data.frame() -> meta_for_limma_subs
    rownames(meta_for_limma_subs) = meta_for_limma_subs$label
    meta_for_limma_subs = meta_for_limma[mat_col_names,]
  }
  

  # check that they match
  stopifnot(identical(meta_for_limma_subs$label, colnames(mat_subs)))
  plex = meta_for_limma_subs$plex
  group = meta_for_limma_subs$group==groups_to_compare[2]
  # number of samples in which each gene was quantified, in the test and reference groups
  n_test = rowSums(!is.na(mat_subs[, group, drop=FALSE]))
  n_reference = rowSums(!is.na(mat_subs[, !group, drop=FALSE]))

  # ideally this design would be ( ~ plex + group)
  # but then any proteins seen only in 1 plex become NA not just for
  # plex but for all variables
  
  design = model.matrix( ~ group)
  fit = lmFit(mat_subs, design)
  fit = eBayes(fit, robust=T)
  intercept = topTable(fit, number=nrow(mat), sort.by='none', coef = 1) %>% 
    as_tibble(rownames = 'gene') %>%
    clean_names() %>%
    rename(intercept = log_fc)
  # this would be coef = 3 if we were doing ~ plex + group.
  # instead it is coef = 2 because we removed plex.
  sig = topTable(fit, number=nrow(mat), sort.by='none', coef = 2) %>% 
    as_tibble(rownames = 'gene') %>%
    clean_names() %>%
    rename(coefficient = log_fc)
  sigrows = nrow(sig)
  intercept %>%
    inner_join(sig, by='gene', suffix=c('_int','_coef')) %>%
    mutate(l2fc = log2((intercept + coefficient)/intercept)) %>%
    select(gene, l2fc, p_value = p_value_coef, p_adj = adj_p_val_coef, avexp = ave_expr_int) %>%
    arrange(p_adj) %>%
    mutate(p_bonf = pmin(p_value*sigrows, 1),
           n_test = n_test[gene],
           n_reference = n_reference[gene]) -> limmacano_group
  
  limmacano_group %>%
    mutate(test_group = comparisons$test[i], reference_group = comparisons$reference[i]) %>%
    relocate(test_group, reference_group) -> limmacano_annotated

  if (i == 1) {
    limmacano_combined = limmacano_annotated
  } else {
    limmacano_combined = rbind(limmacano_combined, limmacano_annotated)
  }


}








gby_gene %>%
  filter(group != 'DBRIDGE') %>%
  filter(!is.na(gene)) %>%
  filter(gene %in% c('NEFL','UCHL1')) %>%
  select(gene, label, group, normed) -> gby_gene_plot

gby_gene_plot$group <- factor(gby_gene_plot$group, levels = c("D178Nsymp", "healthyD178N", "healthycontrol", "npRPD"))


scatter_plot = function(data, plot_gene) {
  
  renorm_max = 50
  
  data %>%
    filter(group != 'DBRIDGE') %>%
    filter(!is.na(gene)) %>%
    filter(gene == plot_gene) %>%
    select(gene, label, group, normed) %>%
    inner_join(meta, by='group') %>%
    mutate(renormed = normed / mean(normed[group %in% 'healthycontrol'])) -> plot_data
 
  plot_data$group <- factor(plot_data$group, levels = c("D178Nsymp", "healthyD178N", "healthycontrol", "npRPD"))
  
  par(mar=c(5,5,3,1))
  xlims = c(0.5,4.5)
  # log y axis, with a little headroom so no points are cut off
  ylims = c(min(plot_data$renormed)/1.25, max(plot_data$renormed)*1.25)
  ticks = log_ticks(ylims)
  plot(x=NA, y=NA, axes=F, ann=F, xaxs='i', yaxs='i', xlim=xlims, ylim=ylims, log='y')
  axis(side=1, at=xlims, lwd.ticks=0, labels=NA)
  mtext(side=1, at=meta$x, text=meta$disp, col=meta$color, padj=1, cex=0.5)
  axis(side=2, at=ylims, lwd.ticks=0, labels=NA)
  axis(side=2, at=ticks$minor, tck=-0.025, labels=NA)
  axis(side=2, at=ticks$major, tck=-0.05, labels=NA)
  axis(side=2, at=ticks$labeled, labels=percent(ticks$labeled), lwd=0, cex.axis=0.7, las=2)
  mtext(side=2, line=3.5, text='% HNV mean', cex=0.8)
  abline(h=1, lty=3, lwd=0.5, col='#A7A7A7')
  
  beeswarm(plot_data$renormed ~ plot_data$x, pwcol=plot_data$color, add = TRUE, pch = 21, corralWidth=0.8, corral='random', log=TRUE)
  
  plot_data %>%
    group_by(group, x, color) %>%
    summarize(.groups='keep',
              mean = mean(renormed),
              l95 = lower(renormed),
              u95 = upper(renormed)) %>%
    ungroup()  -> smry
  
  print(smry)
  supp_scatter(plot_data, smry, 'group', 'normed', paste0('TMT ', plot_gene, ' abundance'))
  
  barwidth = 0.4
  segments(x0=smry$x-barwidth, x1=smry$x+barwidth, y0=smry$mean, col=smry$color, lwd=2)
  arrows(x0=smry$x, y0=pmax(smry$l95, ylims[1]), y1=smry$u95, col=smry$color, code=3, angle=90, length=0.05, lwd=2)

}


scatter_plot_subtype = function(data, plot_gene) {
  
  renorm_max = 50
  
  data %>%
    filter(group != 'DBRIDGE') %>%
    filter(!is.na(gene)) %>%
    filter(!is.na(subgroup)) %>%
    filter(gene == plot_gene) %>%
    select(gene, label, subgroup, normed) %>%
    inner_join(submeta, by='subgroup') %>%
    mutate(renormed = normed / mean(normed)) -> plot_data
  
  plot_data$subgroup <- factor(plot_data$subgroup, levels = c("D178N-129V", "D178N-129M"))
  
  par(mar=c(2.5,5,3,1))
  xlims = c(0.5,2.5)
  # log y axis, with a little headroom so no points are cut off
  ylims = c(min(plot_data$renormed)/1.25, max(plot_data$renormed)*1.25)
  ticks = log_ticks(ylims)
  plot(x=NA, y=NA, axes=F, ann=F, xaxs='i', yaxs='i', xlim=xlims, ylim=ylims, log='y')
  axis(side=1, at=xlims, lwd.ticks=0, labels=NA)
  mtext(side=1, at=submeta$x, text=submeta$disp, col=submeta$color, padj=1, cex=0.5)
  axis(side=2, at=ylims, lwd.ticks=0, labels=NA)
  axis(side=2, at=ticks$minor, tck=-0.025, labels=NA)
  axis(side=2, at=ticks$major, tck=-0.05, labels=NA)
  axis(side=2, at=ticks$labeled, labels=percent(ticks$labeled), lwd=0, cex.axis=0.7, las=2)
  mtext(side=2, line=3.5, text='% overall mean', cex=0.8)
  abline(h=1, lty=3, lwd=0.5, col='#A7A7A7')
  
  
  beeswarm(plot_data$renormed ~ plot_data$x, pwcol=plot_data$color, add = TRUE, pch = 21, corralWidth=0.8, corral='random', log=TRUE)
  
  
  plot_data %>%
    group_by(subgroup, x, color) %>%
    summarize(.groups='keep',
              mean = mean(renormed),
              l95 = lower(renormed),
              u95 = upper(renormed)) %>%
    ungroup()  -> smry
  supp_scatter(plot_data, smry, 'subgroup', 'normed', paste0('TMT ', plot_gene, ' abundance, D178N cis-V vs. cis-M'))
  
  barwidth = 0.4
  segments(x0=smry$x-barwidth, x1=smry$x+barwidth, y0=smry$mean, col=smry$color, lwd=2)
  arrows(x0=smry$x, y0=pmax(smry$l95, ylims[1]), y1=smry$u95, col=smry$color, code=3, angle=90, length=0.05, lwd=2)
  
}



plot_volcano = function(cano, clipwidth=5, ymax=13, label_bonf=FALSE, label_pos=NULL, label_dy=NULL, extra_labels=NULL) {
  
  corrected_threshold = 0.05 / nrow(cano)
  
  cano %>%
    mutate(color = case_when(p_value >= 0.05 ~ '#C9C9C9',
                             p_value < 0.05 & p_value >= corrected_threshold & l2fc < 0 ~ '#FFCCCC',
                             p_value < 0.05 & p_value >= corrected_threshold & l2fc > 0 ~ '#CCCCFF',
                             p_value < corrected_threshold & l2fc < 0 ~ '#BB1111',
                             p_value < corrected_threshold & l2fc > 0 ~ '#1111BB')) -> cano
  
  par(mar=c(3,4,3,4.5))
  xlims = clipwidth*c(-1.05,1.05)
  ylims = c(0, ifelse(is.na(ymax), max(-log10(cano$p_value))*1.05, ymax))
  plot(x=NA, y=NA, axes=F, ann=F, xaxs='i', yaxs='i', xlim=xlims, ylim=ylims)
  
  abline(h=-log10(c(0.05, corrected_threshold)), lwd=0.25)
  mtext(side=4, at=-log10(c(0.05, corrected_threshold)), line=0.25, las=2,
        text=c('nominal\nP < 0.05', 'Bonferroni\nP < 0.05'), cex=0.5)
  
  points(x=clipsym(cano$l2fc,clipwidth), 
         y=pmin(ymax,-log10(cano$p_value)), 
         pch=20, 
         col=cano$color)
  
  cano %>%
    filter(gene %in% c('UCHL1','NEFL','NEFM','PRNP','MAPT','ENO2','SPRN','SNCA','SNCB', extra_labels) |
             rank(p_value) < 3 |
             (label_bonf & p_value < corrected_threshold)) %>%
    pull(gene) -> callout_genes
  
  callouts = cano %>%
    mutate(rank_p = rank(p_value)) %>%
    filter(gene %in% callout_genes) %>%
    mutate(pos = case_when(rank_p == 1 ~ 3,
                           l2fc < 0 ~ 2,
                           l2fc > 0 ~ 4))
  if (label_bonf) {
    # alternate label side (left/right) among the extra Bonferroni genes so neighbors don't overlap
    extra = callouts$p_value < corrected_threshold & callouts$rank_p != 1 &
      !(callouts$gene %in% c('UCHL1','NEFL','NEFM','PRNP','MAPT','ENO2','SPRN','SNCA','SNCB', extra_labels))
    callouts$pos[extra] = rep(c(2,4), length.out=sum(extra))[rank(callouts$l2fc[extra], ties.method='first')]
  }
  # manual overrides, as a named vector gene -> pos (1=below, 2=left, 3=above, 4=right)
  if (!is.null(label_pos)) {
    callouts$pos = ifelse(callouts$gene %in% names(label_pos), label_pos[callouts$gene], callouts$pos)
  }
  # manual vertical nudges to label text only, as a named vector gene -> offset in -log10(P) units
  callouts$dy = 0
  if (!is.null(label_dy)) callouts$dy = ifelse(callouts$gene %in% names(label_dy), label_dy[callouts$gene], 0)
  points(x=clipsym(callouts$l2fc,clipwidth), 
         y=pmin(ymax,-log10(callouts$p_value)), pch=1, cex=0.9)
  
  par(xpd=T)
  text(x=clipsym(callouts$l2fc,clipwidth), 
       y=pmin(ymax,-log10(callouts$p_value)) + callouts$dy, 
       labels=callouts$gene, 
       pos=callouts$pos,
       font=4, cex=0.6, family='mono')
  par(xpd=F)
  
  
  axis(side=1, at=xlims, lwd.ticks=0, labels=NA)
  axis(side=1, at=floor(min(xlims)):ceiling(max(xlims)), tck=-0.025, labels=NA)
  xlab_at = seq(-4, 4, 2)
  xlab_at = xlab_at[xlab_at >= min(xlims) & xlab_at <= max(xlims)]
  axis(side=1, line=-0.5, at=xlab_at, lwd=0, cex.axis=1)
  mtext(side=1, line=1.6, text='log2(fold change)')
  axis(side=2, at=ylims, lwd.ticks=0, labels=NA)
  axis(side=2, at=floor(min(ylims)):ceiling(max(ylims)), tck=-0.025, labels=NA)
  axis(side=2, at=seq(floor(min(ylims)),ceiling(max(ylims)),5), tck=-0.05, cex.axis=0.7, las=2)
  mtext(side=2, line=2, text='-log10(P)')
}




## Figure 1.  #### 
tell_user('done.\nCreating Figure 1...')
if ('figure-1'=='figure-1') {
  
  resx=300
  png('display_items/figure-1.png',width=6.5*resx,height=7.5*resx,res=resx)
  
layout_matrix = matrix(c(1,1,2,2,3,3,
                         4,4,4,4,4,4,
                         5,5,5,6,6,6), nrow=3, byrow=T)
layout(layout_matrix)
panel = 1
fig_no = 1

write_supp_table(limmacano_combined, 'Limma differential abundance results for all protein groups and comparisons (Figures 1A-D and 2A). l2fc = log2 fold change, test vs. reference group.')

# TMT channel labels (plex + label) are replaced by an anonymous sample number, the same in both tables below
tmt_sample_no = function(tbl) tbl %>% mutate(sample = anon_index(paste(plex, label), table_key='tmt_sample')) %>% select(-label) %>% relocate(sample, .before=1)
write_supp_table(tmt_sample_no(peps_rich_deid) %>% arrange(sample, gene, peptide_sequence),
                 'TMT peptide-level data: summed AUC (sumauc), intensity floored at the minimum non-zero value, and ratio to the bridge channel (r2b), per peptide and sample.')
write_supp_table(tmt_sample_no(gby_gene) %>% arrange(sample, gene),
                 'TMT gene-level abundance per sample: geometric mean of peptide ratios to the bridge channel (normed) and number of peptides (n_peps), including the DBRIDGE bridge channels. Basis of Figures 1A-F and 2.')

plot_volcano(limmacano_combined %>% filter(test_group=='D178Nsymp' & reference_group=='healthycontrol'), label_pos=c(NEFM=2, NEFL=2, SNCB=3, MAPT=4, SNCA=4, ENO2=2), label_dy=c(SNCA=-0.2))
mtext(side=3, text='symptomatic D178N vs.\nHNV', cex=0.7)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.5, line = 0); panel = panel + 1
plot_volcano(limmacano_combined %>% filter(test_group=='D178Nsymp' & reference_group=='healthyD178N'), label_pos=c(NEFM=2, NEFL=2, UCHL1=2, PRNP=2, ENO2=2, MAPT=4, SNCB=4, SNCA=1), label_dy=c(PRNP=0.2, SNCB=-0.2, SNCA=0.15))
mtext(side=3, text='symptomatic D178N vs.\nasymptomatic D178N', cex=0.7)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.5, line = 0); panel = panel + 1
plot_volcano(limmacano_combined %>% filter(test_group=='D178Nsymp' & reference_group=='npRPD'), label_pos=c(PRNP=2, SPRN=2, NEFL=4, NEFM=4, SNCB=4, MAPT=4, SNCA=4), label_dy=c(PRNP=0.35, NEFM=-0.2))
mtext(side=3, text='symptomatic D178N vs.\nnpRPD', cex=0.7)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.5, line = 0); panel = panel + 1
plot_volcano(limmacano_combined %>% filter(test_group=='D178Nsymp' & reference_group=='allother'), clipwidth=3, label_bonf=TRUE, label_pos=c(NEFM=1, SCRN1=3, NEFL=4, SNCA=3, SNCB=4, MAPT=4))
mtext(side=3, text='symptomatic D178N vs.\nall other', cex=0.7)
mtext(LETTERS[panel], side=3, cex=1.5, adj = 0, line = 0); panel = panel + 1

scatter_plot(gby_gene, 'NEFL')
mtext(side=3, text='NfL', cex=0.8)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1

scatter_plot(gby_gene, 'UCHL1')
mtext(side=3, text='UCHL1', cex=0.8)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1

silence_is_golden = dev.off()
}
### end Figure 1 ####




## Figure 2. cis-M vs. cis-V  #### 
tell_user('done.\nCreating Figure 2...')
if ('figure-2'=='figure-2') {
  
  resx=300
  png('display_items/figure-2.png',width=6.5*resx,height=6.5*resx,res=resx)
  
  layout_matrix = matrix(c(1,1,1,
                           2,3,4,
                           5,6,7), nrow=3, byrow=T)
  layout(layout_matrix, heights=c(2,1,1))
  panel = 1
  fig_no = 2
  
  # omit proteins observed in only 1 plex
  gby_gene %>%
    group_by(gene) %>%
    summarize(.groups='keep', n_plex = length(unique(plex))) %>%
    ungroup() %>%
    filter(n_plex > 1) -> plex2plus
  
  plot_volcano(limmacano_combined %>% filter(gene %in% plex2plus$gene & test_group=='D178N-129M' & reference_group=='D178N-129V'), clipwidth=3, ymax=7, label_pos=c(NEFM=3, PRNP=4, SNCB=2))
  mtext(side=3, text='symptomatic D178N cis-M vs. cis-V', cex=0.7)
  mtext(side=3, line=-1, at=-1.5, text='← higher in cis-V', cex=0.5)
  mtext(side=3, line=-1, at=1.5, text='higher in cis-M →', cex=0.5)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = 0, line = 0); panel = panel + 1
  
  
  scatter_plot_subtype(gby_gene, 'NEFL')
  mtext(side=3, text='NfL', cex=0.8)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.45, line = 0); panel = panel + 1
  
  scatter_plot_subtype(gby_gene, 'NEFM')
  mtext(side=3, text='NfM', cex=0.8)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.45, line = 0); panel = panel + 1
  
  scatter_plot_subtype(gby_gene, 'PRNP')
  mtext(side=3, text='PrP', cex=0.8)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.45, line = 0); panel = panel + 1
  
  scatter_plot_subtype(gby_gene, 'UCHL1')
  mtext(side=3, text='UCHL1', cex=0.8)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.45, line = 0); panel = panel + 1
  
  scatter_plot_subtype(gby_gene, 'YWHAE')
  mtext(side=3, text='14-3-3 ε', cex=0.8)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.45, line = 0); panel = panel + 1
  
  scatter_plot_subtype(gby_gene, 'YWHAH')
  mtext(side=3, text='14-3-3 η', cex=0.8)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.45, line = 0); panel = panel + 1
  
  
  silence_is_golden = dev.off()
}
### end Figure 2 ####





## Figure 3.  #### 
tell_user('done.\nCreating Figure 3...')
if ('figure-3'=='figure-3') {
  
  resx=300
  png('display_items/figure-3.png',width=6.5*resx,height=5.5*resx,res=resx)
  
  # 10 columns x 6 rows. Right: B, C, D stacked at equal height (2 rows each).
  # Left: A (top half), then the E-F pair (bottom half; the baseline panel gets 3 of 5 columns).
  layout_matrix = cbind(rbind(matrix(1,3,5), cbind(matrix(5,3,3), matrix(6,3,2))),
                        rbind(matrix(2,2,5), matrix(3,2,5), matrix(4,2,5)))
  layout(layout_matrix)
  panel = 1
  fig_no = 3
  

### 2A. UCHL1 Ella ####

uchl1_ella %>%
  inner_join(meta, by='group') -> uchl1_plot
llq = 65.5
par(mar=c(5,4,2,1))
xlims = c(0.5,4.5)
# log y axis, with a little headroom so no points are cut off
ylims = c(min(c(uchl1_plot$uchl1, llq))/1.25, max(uchl1_plot$uchl1)*1.25)
ticks = log_ticks(ylims)
ylims_A = ylims # reused so panel B matches
plot(x=NA, y=NA, axes=F, ann=F, xaxs='i', yaxs='i', xlim=xlims, ylim=ylims, log='y')
axis(side=1, at=xlims, lwd.ticks=0, labels=NA)
mtext(side=1, at=meta$x, text=meta$disp, col=meta$color, padj=1, cex=0.5)
axis(side=2, at=ylims, lwd.ticks=0, labels=NA)
axis(side=2, at=ticks$minor, tck=-0.025, labels=NA)
axis(side=2, at=ticks$major, tck=-0.05, labels=NA)
axis(side=2, at=ticks$labeled, labels=formatC(ticks$labeled, format='fg', big.mark=','), lwd=0, cex.axis=0.7, las=2)
mtext(side=2, line=3, text='UCHL1 (pg/mL)', cex=0.8)
abline(h=llq, col='red', lty=3)
beeswarm(uchl1_plot$uchl1 ~ uchl1_plot$x, pwcol=uchl1_plot$color, pch = 21, add=T, corralWidth=0.8, corral='random', log=TRUE)

uchl1_plot %>%
  group_by(group, x, color) %>%
  summarize(.groups='keep',
            mean = mean(uchl1),
            l95 = lower(uchl1),
            u95 = upper(uchl1)) %>%
  ungroup()  -> smry
supp_scatter(uchl1_plot, smry, 'group', 'uchl1', 'CSF UCHL1 (pg/mL) by group')

barwidth = 0.4
segments(x0=smry$x-barwidth, x1=smry$x+barwidth, y0=smry$mean, col=smry$color, lwd=2)
arrows(x0=smry$x, y0=pmax(smry$l95, ylims[1]), y1=smry$u95, col=smry$color, code=3, angle=90, length=0.05, lwd=2)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1


wilcox_supp(uchl1_ella$uchl1[uchl1_ella$group=='D178Nsymp'], uchl1_ella$uchl1[uchl1_ella$group=='healthycontrol'], 'D178Nsymp vs. healthycontrol')

wilcox_supp(uchl1_ella$uchl1[uchl1_ella$group=='D178Nsymp'], uchl1_ella$uchl1[uchl1_ella$group=='healthyD178N'], 'D178Nsymp vs. healthyD178N')

wilcox_supp(uchl1_ella$uchl1[uchl1_ella$group=='D178Nsymp'], uchl1_ella$uchl1[uchl1_ella$group=='npRPD'], 'D178Nsymp vs. npRPD')


### 129M vs. 129V ####


par(mar=c(3.5,4,2.5,1))
xlims = c(0.5,2.5)
ylims = ylims_A # same log axis as panel A
ticks = log_ticks(ylims)
plot(x=NA, y=NA, axes=F, ann=F, xaxs='i', yaxs='i', xlim=xlims, ylim=ylims, log='y')
axis(side=1, at=xlims, lwd.ticks=0, labels=NA)
mtext(side=1, line=-0.5, at=submeta$x, text=submeta$disp, col=submeta$color, padj=1, cex=0.8)
axis(side=2, at=ylims, lwd.ticks=0, labels=NA)
axis(side=2, at=ticks$minor, tck=-0.025, labels=NA)
axis(side=2, at=ticks$major, tck=-0.05, labels=NA)
axis(side=2, at=ticks$labeled, labels=formatC(ticks$labeled, format='fg', big.mark=','), lwd=0, cex.axis=0.7, las=2)
mtext(side=2, line=3, text='UCHL1 (pg/mL)', cex=0.8)
llq = 65.5
abline(h=llq, col='red', lty=3)
uchl1_ella %>%
  inner_join(submeta, by='subgroup') -> uchl1_plot
beeswarm(uchl1_plot$uchl1 ~ uchl1_plot$x, pwcol=uchl1_plot$color, pch = 21, add=T, corralWidth=0.8, corral='random', log=TRUE)

uchl1_plot %>%
  group_by(subgroup, x, color) %>%
  summarize(.groups='keep',
            mean = mean(uchl1),
            l95 = lower(uchl1),
            u95 = upper(uchl1)) %>%
  ungroup()  -> smry
supp_scatter(uchl1_plot, smry, 'subgroup', 'uchl1', 'CSF UCHL1 (pg/mL), D178N cis-V vs. cis-M', individual=FALSE) # individual values are already in the by-group table

barwidth = 0.4
segments(x0=smry$x-barwidth, x1=smry$x+barwidth, y0=smry$mean, col=smry$color, lwd=2)
arrows(x0=smry$x, y0=pmax(smry$l95, ylims[1]), y1=smry$u95, col=smry$color, code=3, angle=90, length=0.05, lwd=2)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1

wilcox_supp(uchl1_ella$uchl1[uchl1_ella$subgroup=='D178N-129M'], uchl1_ella$uchl1[uchl1_ella$subgroup=='D178N-129V'], 'D178N-129M vs. D178N-129V')



### 2B. UCHL1 ROC vs. npRPD ####
par(mar=c(3.5,4,2.5,1))

roc_color = '#A904A9'
uchl1_ella %>%
  filter(group %in% c('D178Nsymp','npRPD')) -> roc_data
roc_plot = roc(roc_data$group, roc_data$uchl1)
supp_roc(roc_plot, 'CSF UCHL1, symptomatic D178N vs. npRPD')
plot(NA, NA, xlim=c(1,-0.05), ylim=c(0,1.05), xaxs='i', yaxs='i', axes=F, ann=F)
axis(side=1, at=0:4/4, labels=percent(0:4/4))
mtext(side=1, line=2.2, text='specificity', cex=0.8)
axis(side=2, at=0:4/4, labels=percent(0:4/4), las=2)
mtext(side=2, line=3.0, text='sensitivity', cex=0.8)
points(roc_plot$specificities,roc_plot$sensitivities, type='l', lwd=2, col=roc_color)
mtext(side=3, line=1, text='symptomatic D178N vs. npRPD', cex=0.8)
mtext(side=3, line=0, text=paste0('AUC = ',formatC(auc(roc_plot), format='f', digits=2)), cex=0.8)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1

### 2C. UCHL1 ROC vs. healthy ####
uchl1_ella %>%
  filter(group %in% c('D178Nsymp','healthyD178N','healthycontrol')) %>%
  mutate(supergroup = case_when(grepl('healthy', group) ~ 'healthy',
                                grepl('D178Nsymp',group) ~ 'D178Nsymp')) -> roc_data
roc_plot = roc(roc_data$supergroup, roc_data$uchl1)
supp_roc(roc_plot, 'CSF UCHL1, symptomatic D178N vs. healthy D178N and HNV')
plot(NA, NA, xlim=c(1,-0.05), ylim=c(0,1.05), xaxs='i', yaxs='i', axes=F, ann=F)
axis(side=1, at=0:4/4, labels=percent(0:4/4))
mtext(side=1, line=2.2, text='specificity', cex=0.8)
axis(side=2, at=0:4/4, labels=percent(0:4/4), las=2)
mtext(side=2, line=3.0, text='sensitivity', cex=0.8)
points(roc_plot$specificities,roc_plot$sensitivities, type='l', lwd=2, col=roc_color)
mtext(side=3, line=1, text='symptomatic D178N vs. healthy D178N & HNV', cex=0.8)
mtext(side=3, line=0, text=paste0('AUC = ',formatC(auc(roc_plot), format='f', digits=2)), cex=0.8)
mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1

### 3E-F. UCHL1 change from baseline, and approaching onset ####
plot_biom_delta(uchl1_ella, 'uchl1', 'CSF UCHL1')

write_wilcox_table('Wilcoxon rank-sum tests for CSF UCHL1 (Figures 3A-B).')

silence_is_golden = dev.off()
}
### end Figure 3 ####










## Figure 4.  #### 
tell_user('done.\nCreating Figure 4...')
if ('figure-4'=='figure-4') {
  
  resx=300
  png('display_items/figure-4.png',width=6.5*resx,height=7.5*resx,res=resx)
  
  # 10 columns x 12 rows. Right: B, C, D stacked at equal height (4 rows each).
  # Left: A, the E-F pair and the G-H pair, also at equal height (4 rows each).
  layout_matrix = cbind(rbind(matrix(1,4,5), cbind(matrix(5,4,3), matrix(6,4,2)), cbind(matrix(7,4,3), matrix(8,4,2))),
                        rbind(matrix(2,4,5), matrix(3,4,5), matrix(4,4,5)))
  layout(layout_matrix)
  panel = 1
  fig_no = 4
  
  
  ### 2A. NfL Ella ####
  
  nfl_ella %>%
    inner_join(meta, by='group') %>%
    filter(!is.na(csf_nfl)) -> nfl_plot
  llq = 65.5
  par(mar=c(5,4,2,1))
  xlims = c(0.5,4.5)
  # log y axis, with a little headroom so no points are cut off
  ylims = c(min(c(nfl_plot$csf_nfl, llq))/1.25, max(nfl_plot$csf_nfl)*1.25)
  ticks = log_ticks(ylims)
  ylims_A = ylims # reused so panel B matches
  plot(x=NA, y=NA, axes=F, ann=F, xaxs='i', yaxs='i', xlim=xlims, ylim=ylims, log='y')
  axis(side=1, at=xlims, lwd.ticks=0, labels=NA)
  mtext(side=1, at=meta$x, text=meta$disp, col=meta$color, padj=1, cex=0.5)
  axis(side=2, at=ylims, lwd.ticks=0, labels=NA)
  axis(side=2, at=ticks$minor, tck=-0.025, labels=NA)
  axis(side=2, at=ticks$major, tck=-0.05, labels=NA)
  axis(side=2, at=ticks$labeled, labels=formatC(ticks$labeled, format='fg', big.mark=','), lwd=0, cex.axis=0.7, las=2)
  mtext(side=2, line=3, text='CSF NfL (pg/mL)', cex=0.8)
  abline(h=llq, col='red', lty=3)
  beeswarm(nfl_plot$csf_nfl ~ nfl_plot$x, pwcol=nfl_plot$color, pch = 21, add=T, corralWidth=0.8, corral='random', log=TRUE)
  
  nfl_plot %>%
    group_by(group, x, color) %>%
    summarize(.groups='keep',
              mean = mean(csf_nfl),
              l95 = lower(csf_nfl),
              u95 = upper(csf_nfl)) %>%
    ungroup()  -> smry
  supp_scatter(nfl_plot, smry, 'group', 'csf_nfl', 'CSF NfL (pg/mL) by group')
  
  barwidth = 0.4
  segments(x0=smry$x-barwidth, x1=smry$x+barwidth, y0=smry$mean, col=smry$color, lwd=2)
  arrows(x0=smry$x, y0=pmax(smry$l95, ylims[1]), y1=smry$u95, col=smry$color, code=3, angle=90, length=0.05, lwd=2)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1
  
  
  wilcox_supp(nfl_ella$csf_nfl[nfl_ella$group=='D178Nsymp'], nfl_ella$csf_nfl[nfl_ella$group %in% c('healthyD178N','healthycontrol')], 'D178Nsymp vs. healthy (D178N + control)')
  
  wilcox_supp(nfl_ella$csf_nfl[nfl_ella$group=='D178Nsymp'], nfl_ella$csf_nfl[nfl_ella$group=='npRPD'], 'D178Nsymp vs. npRPD')
  
  
  
  ### 129M vs. 129V ####
  
  par(mar=c(3.5,4,2.5,1))
  xlims = c(0.5,2.5)
  ylims = ylims_A # same log axis as panel A
  ticks = log_ticks(ylims)
  plot(x=NA, y=NA, axes=F, ann=F, xaxs='i', yaxs='i', xlim=xlims, ylim=ylims, log='y')
  axis(side=1, at=xlims, lwd.ticks=0, labels=NA)
  mtext(side=1, line=-0.5, at=submeta$x, text=submeta$disp, col=submeta$color, padj=1, cex=0.8)
  axis(side=2, at=ylims, lwd.ticks=0, labels=NA)
  axis(side=2, at=ticks$minor, tck=-0.025, labels=NA)
  axis(side=2, at=ticks$major, tck=-0.05, labels=NA)
  axis(side=2, at=ticks$labeled, labels=formatC(ticks$labeled, format='fg', big.mark=','), lwd=0, cex.axis=0.7, las=2)
  mtext(side=2, line=3, text='CSF NfL (pg/mL)', cex=0.8)
  llq = 65.5
  abline(h=llq, col='red', lty=3)
  nfl_ella %>%
    inner_join(submeta, by='subgroup') -> nfl_plot
  beeswarm(nfl_plot$csf_nfl ~ nfl_plot$x, pwcol=nfl_plot$color, pch = 21, add=T, corralWidth=0.8, corral='random', log=TRUE)
  
  nfl_plot %>%
    group_by(subgroup, x, color) %>%
    summarize(.groups='keep',
              mean = mean(csf_nfl),
              l95 = lower(csf_nfl),
              u95 = upper(csf_nfl)) %>%
    ungroup()  -> smry
  supp_scatter(nfl_plot, smry, 'subgroup', 'csf_nfl', 'CSF NfL (pg/mL), D178N cis-V vs. cis-M', individual=FALSE) # individual values are already in the by-group table
  
  barwidth = 0.4
  segments(x0=smry$x-barwidth, x1=smry$x+barwidth, y0=smry$mean, col=smry$color, lwd=2)
  arrows(x0=smry$x, y0=pmax(smry$l95, ylims[1]), y1=smry$u95, col=smry$color, code=3, angle=90, length=0.05, lwd=2)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1
  
  wilcox_supp(nfl_ella$csf_nfl[nfl_ella$subgroup=='D178N-129M'], nfl_ella$csf_nfl[nfl_ella$subgroup=='D178N-129V'], 'D178N-129M vs. D178N-129V')
  
  
  
  ### 2B. NfL ROC vs. npRPD ####
  par(mar=c(3.5,4,2.5,1))
  
  roc_color = '#A904A9'
  nfl_ella %>%
    filter(group %in% c('D178Nsymp','npRPD')) -> roc_data
  roc_plot = roc(roc_data$group, roc_data$csf_nfl)
  supp_roc(roc_plot, 'CSF NfL, symptomatic D178N vs. npRPD')
  plot(NA, NA, xlim=c(1,-0.05), ylim=c(0,1.05), xaxs='i', yaxs='i', axes=F, ann=F)
  axis(side=1, at=0:4/4, labels=percent(0:4/4))
  mtext(side=1, line=2.2, text='specificity', cex=0.8)
  axis(side=2, at=0:4/4, labels=percent(0:4/4), las=2)
  mtext(side=2, line=3.0, text='sensitivity', cex=0.8)
  points(roc_plot$specificities,roc_plot$sensitivities, type='l', lwd=2, col=roc_color)
  mtext(side=3, line=1, text='symptomatic D178N vs. npRPD', cex=0.8)
  mtext(side=3, line=0, text=paste0('AUC = ',formatC(auc(roc_plot), format='f', digits=2)), cex=0.8)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1
  
  ### 2C. NfL ROC vs. healthy ####
  nfl_ella %>%
    filter(group %in% c('D178Nsymp','healthyD178N','healthycontrol')) %>%
    mutate(supergroup = case_when(grepl('healthy', group) ~ 'healthy',
                                  grepl('D178Nsymp',group) ~ 'D178Nsymp')) -> roc_data
  roc_plot = roc(roc_data$supergroup, roc_data$csf_nfl)
  supp_roc(roc_plot, 'CSF NfL, symptomatic D178N vs. healthy D178N and HNV')
  plot(NA, NA, xlim=c(1,-0.05), ylim=c(0,1.05), xaxs='i', yaxs='i', axes=F, ann=F)
  axis(side=1, at=0:4/4, labels=percent(0:4/4))
  mtext(side=1, line=2.2, text='specificity', cex=0.8)
  axis(side=2, at=0:4/4, labels=percent(0:4/4), las=2)
  mtext(side=2, line=3.0, text='sensitivity', cex=0.8)
  points(roc_plot$specificities,roc_plot$sensitivities, type='l', lwd=2, col=roc_color)
  mtext(side=3, line=1, text='symptomatic D178N vs. healthy D178N & HNV', cex=0.8)
  mtext(side=3, line=0, text=paste0('AUC = ',formatC(auc(roc_plot), format='f', digits=2)), cex=0.8)
  mtext(LETTERS[panel], side=3, cex=1.5, adj = -0.2, line = 0); panel = panel + 1
  
  ### 4E-F. CSF NfL change from baseline, and approaching onset ####
  plot_biom_delta(nfl_ella, 'csf_nfl', 'CSF NfL')
  
  ### 4G-H. same for plasma NfL ####
  plot_biom_delta(plasma_nfl, 'plasma_nfl', 'Plasma NfL')
  
  write_wilcox_table('Wilcoxon rank-sum tests for CSF NfL (Figures 4A-B).')
  write_supp_table(read_tsv('data/analytic/nfl_years_on_model.tsv', col_types=cols()),
                   'Linear models of log CSF and plasma NfL vs. true years from baseline in carriers (Figures 4E and 4G).')
  
  silence_is_golden = dev.off()
}
### end Figure 4 ####


## EP-QuIC tables ####
tell_user('done.\nCreating EP-QuIC tables...')

epquic_call_threshold = 4 # fold change over baseline

# one row per sample and timepoint: number of positive replicates out of total
epquic %>%
  mutate(call = fold_change > epquic_call_threshold) %>%
  filter(timepoint_h > 24) %>%
  group_by(hexid, disp_years_on, group, subgroup, codon129, shaprp_rtquic, timepoint_h) %>%
  summarize(.groups='drop',
            pos = sum(call),
            tot = n()) -> individual_calls

# supplement: sample-level calls (identifiers removed, sorted by group) and replicate-level values
write_supp_table(individual_calls %>% ungroup() %>% select(group, subgroup, codon129, shaprp_rtquic, timepoint_h, positive_replicates=pos, total_replicates=tot) %>%
                   arrange(timepoint_h, group, subgroup, desc(positive_replicates)),
                 'EP-QuIC number of positive replicates (fold change over baseline > 4) per sample and timepoint (Tables 2 and S1).')
# sample_id is a random number, specific to this table, that groups the replicate wells of one CSF sample
# (a sample = one hexid + disp_years_on). It cannot be linked to other tables or to the private ID key.
write_supp_table(epquic %>%
                   mutate(sample_id = anon_index(paste(hexid, disp_years_on), table_key='epquic_sample')) %>%
                   select(sample_id, group, subgroup, codon129, shaprp_rtquic, replicate, timepoint_h, raw_value, baseline_value, fold_change) %>%
                   arrange(sample_id, timepoint_h, replicate),
                 'EP-QuIC replicate-level fluorescence and fold change over baseline. sample_id identifies replicate wells of the same CSF sample (random, specific to this table).')

group_order = c('D178Nsymp','healthyD178N','healthycontrol','npRPD','poscon')

# a sample is positive if >= 2 replicates are positive, indeterminate if 1, negative if 0
summarize_calls = function(calls, by, breakdown) {
  calls %>%
    group_by(timepoint_h, level = .data[[by]]) %>%
    summarize(.groups='drop',
              positive = sum(pos >= 2),
              indeterminate = sum(pos == 1),
              negative = sum(pos == 0),
              total = n()) %>%
    mutate(breakdown = breakdown, level = replace_na(level, 'not available')) %>%
    relocate(timepoint_h, breakdown, level)
}

by_group = function(calls) {
  summarize_calls(calls, 'group', 'group') %>%
    arrange(match(level, group_order))
}
by_dsymp = function(calls, by, breakdown) {
  summarize_calls(calls %>% filter(group=='D178Nsymp'), by, breakdown)
}

### Table 2. 42 hours, by group and by D178Nsymp subgroup ####
calls42 = individual_calls %>% filter(timepoint_h == 42)

# Wilson score interval for a binomial proportion x/n
wilson = function(x, n, ci=0.95) {
  z = qnorm(1 - (1-ci)/2)
  phat = x/n
  center = (phat + z^2/(2*n)) / (1 + z^2/n)
  half = z * sqrt(phat*(1-phat)/n + z^2/(4*n^2)) / (1 + z^2/n)
  list(lower = pmax(center - half, 0), upper = pmin(center + half, 1))
}

# sensitivity = positive / total, as mean (Wilson 95% CI)
add_sensitivity = function(tbl) {
  ci = wilson(tbl$positive, tbl$total)
  tbl %>%
    mutate(sensitivity = paste0(percent(positive/total), ' (', percent(ci$lower), '-', percent(ci$upper), ')'))
}

table_2 = rbind(by_group(calls42),
                by_dsymp(calls42, 'subgroup', 'D178Nsymp by subgroup')) %>%
  select(-timepoint_h) %>%
  add_sensitivity()

write_tsv(table_2, 'display_items/table_2.tsv')
print(table_2)

### Table S1. 48 and 66 hours; 42 hours by sHaPrP RT-QuIC status and codon 129 ####
calls48 = individual_calls %>% filter(timepoint_h == 48)
calls66 = individual_calls %>% filter(timepoint_h == 66)

table_s1 = rbind(by_group(calls48),
                 by_dsymp(calls48, 'subgroup', 'D178Nsymp by subgroup'),
                 by_group(calls66),
                 by_dsymp(calls66, 'subgroup', 'D178Nsymp by subgroup'),
                 by_dsymp(calls42, 'shaprp_rtquic', 'D178Nsymp by sHaPrP RT-QuIC'),
                 by_dsymp(calls42, 'codon129', 'D178Nsymp by codon 129'))

write_tsv(table_s1, 'display_items/table_s1.tsv')
print(table_s1, n=Inf)


### DM024 substrate EP-QuIC: positive replicates by sample and timepoint ####
tell_user('done.\nAnalyzing DM024 EP-QuIC...')
dm024 = read_tsv('data/analytic/quic_dm024.tsv', col_types=cols())

# fold change of each well over its own initial read; positive if > epquic_call_threshold
dm024 %>%
  group_by(plate_number, well) %>%
  mutate(initial = fluorescence[timepoint_h == 0],
         fold_change = fluorescence / initial) %>%
  ungroup() %>%
  filter(timepoint_h > 0) %>%
  mutate(call = fold_change > epquic_call_threshold) -> dm024_wells

dm024_wells %>%
  group_by(plate_number, sample, group, subgroup, timepoint_h) %>%
  summarize(.groups='drop', positive = sum(call), total = n()) %>%
  mutate(positive_replicates = paste0(positive, '/', total)) %>%
  arrange(plate_number, timepoint_h, sample) -> dm024_calls
stopifnot(all(dm024_calls$total == 3))

# group level: number of samples with 0/3, 1/3, 2/3, 3/3 positive replicates at each timepoint
dm024_calls %>%
  mutate(positive_replicates = factor(positive_replicates, levels=paste0(0:3, '/3'))) %>%
  count(timepoint_h, group, positive_replicates, .drop=FALSE) %>%
  filter(group %in% unique(dm024_calls$group)) %>%
  pivot_wider(names_from=positive_replicates, values_from=n, names_prefix='samples_with_') %>%
  mutate(total_samples = rowSums(across(starts_with('samples_with_')))) %>%
  filter(total_samples > 0) %>%
  arrange(timepoint_h, group) -> dm024_by_group
print(dm024_calls, n=Inf)
print(dm024_by_group, n=Inf)

### Table S2. DM024 substrate, 66 h: sensitivity by diagnostic group ####
# sample positive = >= 2/3 replicates positive; sensitivity = positive / total samples (Wilson 95% CI)
dm024_calls %>%
  filter(timepoint_h == 66, group %in% c('Non CJD','FFI','GSS','E200K')) %>%
  rename(pos = positive) %>% # avoid summarize() below seeing its own new 'positive' column
  group_by(group) %>%
  summarize(.groups='drop',
            positive = sum(pos >= 2),
            indeterminate = sum(pos == 1),
            negative = sum(pos == 0),
            total = n()) %>%
  arrange(match(group, c('Non CJD','FFI','GSS','E200K'))) %>%
  add_sensitivity() -> table_s2
write_tsv(table_s2, 'display_items/table_s2.tsv')
print(table_s2)

write_supp_table(dm024_wells %>% select(plate_number, well, sample, group, subgroup, timepoint_h, initial_fluorescence=initial, fluorescence, fold_change, positive=call),
                 'DM024 substrate EP-QuIC: well-level fluorescence, fold change over initial read, and positive call (> 4-fold). Control wells included.')
write_supp_table(dm024_calls %>% select(-positive, -total) %>% mutate(positive_replicates = paste0(positive_replicates)) ,
                 'DM024 substrate EP-QuIC: positive replicates (of 3) per sample at each non-initial timepoint (50 h where read, 66 h).')
write_supp_table(dm024_by_group, 'DM024 substrate EP-QuIC: number of samples with 0/3, 1/3, 2/3 or 3/3 positive replicates, by diagnostic group and timepoint.')

save_supplement()
tell_user('done.\n')
