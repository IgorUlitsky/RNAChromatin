# need to correct treatment 1 and 2 in gsmTbl input

gsmTbl %>%
  select(gse, gsm, cellLine, probeTarget, probeType, targetTx, sampleType, treatment1, treatment2, genotype, species, method, rnaType) %>%
  group_by(gse, targetTx, treatment1, treatment2, genotype) %>%
  mutate(
    antisense_gsm = ifelse(rnaType == 'AS-control', str_c(gsm[rnaType == 'AS-control'], collapse = ','), NA),
    sense_gsm = ifelse(rnaType == 'AS-control', str_c(gsm[rnaType != 'AS-control'], collapse = ','), NA),
    peakDir = 'current'
    # peakDir = ifelse(targetTx == 'Xist', 'exclusion_current', 'current')
  ) %>%
  ungroup %>%
  # keeping only rows which have an associated AS-control
  filter(rnaType == 'AS-control') %>%
  separate_rows(sense_gsm, sep = ',') %>%
  select(species, gse, antisense_gsm, sense_gsm, targetTx, peakDir) %>%
  # dplyr::rename(antisense_gsm = gsm) %>%
  write_tsv(qq('@{chirp_dir}mouse/plots/antisense_probes/antisense_sense_input_2.tsv'))

# ~/chirp/code/antisense_sense_overlap_2.sh ~/chirp/mouse/plots/antisense_probes/antisense_sense_input.tsv ~/chirp/mouse/plots/antisense_probes/antisense_sense_output.tsv ~/chirp/


antisenseTbl <- read_tsv(qq('@{chirp_dir}/mouse/plots/antisense_probes/antisense_sense_output_3.tsv')) %>%
  mutate(
    chrCategory = ifelse(str_detect(chromosome, 'chrX'), 'chrX', 'rest')
  ) %>%
  group_by(species, gse, antisense_gsm, sense_gsm, targetTx, chrCategory) %>%
  summarise(
    antisense_count = sum(antisense_count),
    sense_count = sum(sense_count),
    antisense_overlap_count = sum(antisense_overlap_count),
    sense_overlap_count = sum(sense_overlap_count)
  ) %>%
  ungroup %>%
  left_join(.,gsmTblSkim %>% select(gsm, treatment1, treatment2, genotype) %>% dplyr::rename(sense_gsm = gsm)) %>%
  mutate(
    treatmentGenotype = coalesce(treatment1, treatment2, genotype),
    antisense_overlap_pct = antisense_overlap_count/antisense_count,
    sense_overlap_pct = sense_overlap_count/sense_count,
    overlap_count_dif = abs(antisense_overlap_count-sense_overlap_count)
  ) %>%
  select(-c(treatment1, treatment2, genotype))

antisenseTbl %>%
  filter(targetTx == 'Xist') %>%
  mutate(sense_overlap_full_pct = 1) %>%
  tidyplot() %>%
  # determining plot size
  adjust_size(width = 165.001, height = 30, unit = 'mm') %>%
  # plotting a filled column represeting the whole set of peaks
  add(geom_col(aes(x = sense_gsm, y = sense_overlap_full_pct, group = chrCategory, fill = chrCategory), position = 'dodge', color = NA)) %>%
  add(scale_fill_manual(values = c('#023047', '#fdb714'))) %>%
  # plotting an overlay layer representing the sense peaks (the probe sets which can bind the target transcript) which have overlaps with the antisense peaks (the probe set which cannot bind the target transcript)
  add(geom_col(aes(x = sense_gsm, y = sense_overlap_pct, group = chrCategory), alpha = 0.8, fill = 'white', position = 'dodge', color = 'black')) %>%
  # facetting plot according to target transcript, study, treatment and genotype
  add(facet_nested(cols = vars(targetTx, gse, treatmentGenotype), scales = 'free_x', space = 'free_x', solo_line = T, nest_line = T)) %>%
  # stylistic modifications to plot
  add(labs(x = "sense samples", y = "% sense peaks intersecting\nantisense peaks")) %>%
  add(theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))) %>%
  add(scale_y_continuous(limits = c(0, 1), labels = scales::comma))


