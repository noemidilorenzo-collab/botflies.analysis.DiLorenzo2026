#==============================================================================
#MAMMALIAN HOST TRAITS SHAPE THE FUNCTIONAL DIVERSITY OF BOT FLIES
#Complete analysis workflow accompanying the manuscript (Di Lorenzo et al.,
#DOI: 10.1111/eea.70190).
#
#Data for replicability (Zenodo): https://doi.org/10.5281/zenodo.22856491
#External datasets used to extract mammal traits and phylogeny:
# - COMBINE (Soria et al., 2021)
# - PHYLACINE 1.2 (Faurby et al., 2018)
#
#Script structure (the section numbers follow the order of the analyses):
#   1. Phylogenetic eigenvectors of the host species (PHYLACINE)
#   2. Association between bot fly genera and host families
#   3. Collinearity check (GVIF) of the host traits
#   4. GAM of bot fly richness per host species (Figure 1, Figure S2)
#   5. Functional spaces of bot flies and hosts
#   6. Functional-space maps by myiasis type (Figure 4)
#   7. Realm-level taxonomic and functional richness (Figure 5)
#   8. Functional distinctiveness and null-model tests (Figure 6)
#
#All figures and tables are written to the folder "output/".
#==============================================================================

#0.SETUP ======================================================================
required_packages <- c("readxl", "dplyr", "tidyr", "tibble", "ggplot2", "pheatmap",
  "patchwork", "ggrepel", "car", "ape", "mgcv", "FD", "vegan", "funspace", "MASS", 
  "scales", "grid")

#Folder for the output tables and figures
output_dir <- file.path(getwd(), "output")
dir.create(output_dir, showWarnings = FALSE)

#botflies.dataset2026 <- readxl::read_excel("botflies_dataset2026.xlsx")

#1.PHYLACINE EIGENVECTORS ======================================================
#Host phylogenetic structure is summarised with the first K = 14 eigenvectors
#(EV1-EV14) of a PCoA on the cophenetic distances of the PHYLACINE tree,
#pruned to the host species of the dataset. The eigenvectors are used as
#smooth terms in the GAM (section 4) to account for phylogenetic non-independence.
K <- 14L
ev_cols <- paste0("EV", seq_len(K))
data <- botflies.dataset2026
if (!all(ev_cols %in% names(data))) {
  # Download the PHYLACINE 1.2.1 phylogeny from Zenodo (only the first time)
  url <- "https://zenodo.org/records/3690867/files/PHYLACINE_v1.2.1.zip"
  zipf <- file.path(getwd(), "PHYLACINE_v1.2.1.zip")
  if (!dir.exists(file.path(getwd(), "PHYLACINE_v1.2.1"))) {
    utils::download.file(url, zipf, mode = "wb")
    utils::unzip(zipf, exdir = file.path(getwd(), "PHYLACINE_v1.2.1"))
  }
  tree_raw <- ape::read.nexus(
    file.path(
      getwd(), "PHYLACINE_v1.2.1", "Data", "Phylogenies",
      "Complete_phylogeny.nex"))
  tree <- if (inherits(tree_raw, "multiPhylo")) tree_raw[[1]] else tree_raw

  #Match bot flies dataset names and tree tip labels 
  clean <- function(x) {
    x <- trimws(x)
    x <- gsub("\\s+", "_", x)
    x <- gsub("__+", "_", x)
    tolower(x)
  }
  dm <- data %>%
    mutate(phy_key = clean(phylacine_binomial))
  sp_key <- unique(dm$phy_key)
  sp_key <- sp_key[!is.na(sp_key) & sp_key != "na" & sp_key != ""]
  tip_map <- setNames(tree$tip.label, clean(tree$tip.label))
  keep_tips <- unname(tip_map[intersect(sp_key, names(tip_map))])
  keep_tips <- keep_tips[!is.na(keep_tips)]

  #Prune the tree to the host species, run the PCoA and keep the first K axes
  tree2 <- ape::keep.tip(tree, keep_tips)
  PC <- ape::pcoa(stats::cophenetic(tree2))
  EV <- as.data.frame(PC$vectors[, seq_len(K), drop = FALSE])
  names(EV) <- ev_cols
  EV$phy_key <- clean(rownames(EV))

  #Attach the eigenvectors to the dataset
  dm2 <- dm %>%
    select(-any_of(ev_cols)) %>%
    left_join(EV, by = "phy_key")
  data <- dm2
}


#2.GENUS-HOST FAMILY ASSOCIATIONS ==============================================
#Contingency table: number of bot fly species per genus x host family
tab <- data %>%
  filter(
    !is.na(oestridae_species),
    !is.na(oestridae_genus),
    !is.na(host_family)) %>%
  mutate(oestridae_genus = trimws(as.character(oestridae_genus)),
    host_family = trimws(as.character(host_family))) %>%
  distinct(oestridae_species, oestridae_genus, host_family) %>%
  xtabs(~ oestridae_genus + host_family, data = .)
#Chi-squared test of association between bot fly genera and host families,
#with Monte Carlo p-value (9999 replicates)
set.seed(123)
test <- stats::chisq.test(tab, simulate.p.value = TRUE, B = 9999)
print(test)

#Standardized residuals of the test reshaped to a genus x family matrix
res_long <- as.data.frame(as.table(test$stdres))
names(res_long) <- c("oestridae_genus", "host_family", "stdres")
res_long$host_family <- factor(res_long$host_family,
                               levels = sort(unique(res_long$host_family)))
res_long$oestridae_genus <- factor(res_long$oestridae_genus,
                               levels = sort(unique(res_long$oestridae_genus)))
mat <- xtabs(stdres ~ oestridae_genus + host_family, data = res_long)
#Heatmap of the standardized residuals 
pheat.genus <- pheatmap::pheatmap(mat, color = grDevices::colorRampPalette(
    c("#2c6da4", "#f5f5f5", "#B2182B"))(100),
  cluster_rows = FALSE, cluster_cols = FALSE, display_numbers = TRUE,
  number_format = "%.1f",
  number_color = "black",
  border_color = NA,
  fontsize = 10,
  fontsize_number = 8,
  angle_col = 90,
  silent = TRUE)
png(file.path(output_dir, "heatmap_genus_hostfamily.png"),
  width = 3000, height = 2400, res = 300, bg = "white")
grid::grid.newpage()
grid::grid.draw(pheat.genus$gtable)
grDevices::dev.off()

#3.HOST-TRAIT GVIF CHECK =======================================================

#Host traits included as predictors in the GVIF check and in the GAM
trait_vars <- c("adult_mass_g", "hibernation_torpor", "habitat_breadth_n",
  "fossoriality", "density_n_km2", "activity_cycle",
  "det_diet_breadth_n", "trophic_level", "foraging_stratum")
preds_keep <- trait_vars
#One row per host species, complete cases only; categorical traits as factors
selectedvar <- data %>%
  filter(!is.na(host_species), !is.na(host_order)) %>%
  distinct(host_species, .keep_all = TRUE) %>%
  select(all_of(preds_keep)) %>%
  mutate(hibernation_torpor = factor(hibernation_torpor),
         fossoriality = factor(fossoriality),
         activity_cycle = factor(activity_cycle),
         trophic_level = factor(trophic_level),
         foraging_stratum = factor(foraging_stratum)) %>%
  tidyr::drop_na()
#GVIF of the predictors, computed on a dummy random response
set.seed(1)
selectedvar$.__dummy__ <- stats::rnorm(nrow(selectedvar))
vif_list <- car::vif(stats::lm(.__dummy__ ~ ., data = selectedvar))
#Table of GVIF and adjusted GVIF = GVIF^(1/(2*Df)) (comparable across predictors)
if (is.matrix(vif_list)) {
  vif_array <- data.frame(variable = rownames(vif_list), GVIF = vif_list[, "GVIF"],
    Df = vif_list[, "Df"], GVIF_adjusted = vif_list[, "GVIF^(1/(2*Df))"],
    row.names = NULL)
  } else {
  vif_array <- data.frame(variable = names(vif_list), GVIF = as.numeric(vif_list),
    Df = 1, GVIF_adjusted = sqrt(as.numeric(vif_list)), row.names = NULL)
  }

print(vif_array)

#4.GAM MODEL ===================================================================

#GAM response: number of bot fly species recorded per host species.
#Predictors: host traits (section 3), biogeographic realm and phylogenetic eigenvectors.

#First non-missing value of a vector (to collapse species-level traits)
first_non_missing <- function(x) {
  i <- which(!is.na(x))
  if (length(i) == 0L) {
    return(x[NA_integer_])
  }
  x[i[1]]
}

#Clean host/bot fly names and recode the categorical traits with explicit labels
data0 <- data %>% 
  mutate( host_species = trimws(as.character(host_species)),
    host_order = trimws(as.character(host_order)),
    oestridae_species_clean = trimws(as.character(oestridae_species)),
    oestridae_species_clean = ifelse(
      is.na(oestridae_species_clean) |oestridae_species_clean == "" |
        toupper(oestridae_species_clean) == "NA", NA_character_,
      oestridae_species_clean),activity_cycle = factor(
      as.character(activity_cycle),levels = c("1", "2", "3"),
      labels = c("nocturnal", "crepuscular", "diurnal")),
    hibernation_torpor = factor(as.character(hibernation_torpor),
      levels = c("0", "1"),labels = c("no", "yes")),
    fossoriality = factor(as.character(fossoriality),levels = c("1", "2"),
      labels = c("ground_fossorial", "above_ground")),
    foraging_stratum = factor(as.character(foraging_stratum),
      levels = c("M", "G", "S", "Ar", "A"),
      labels = c("marine", "ground", "scansorial", "arboreal", "aerial")),
    trophic_level = trimws(as.character(trophic_level)),
    trophic_level = ifelse(is.na(trophic_level) |trophic_level == "" |
        toupper(trophic_level) == "NA",NA_character_,trophic_level),
    trophic_level = factor(trophic_level)) %>%
  filter(!is.na(host_species), host_species != "", toupper(host_species) != "NA",
    !is.na(host_order), host_order != "", toupper(host_order) != "NA")

#Response variable: number of distinct bot fly species per host species
y_data <- data0 %>%
  group_by(host_species) %>%
  summarise(n_oestridae_species = n_distinct(oestridae_species_clean,
      na.rm = TRUE),.groups = "drop")
#Host traits, one value per host species
traits_data <- data0 %>%
  group_by(host_species) %>%
  summarise(across(all_of(trait_vars), first_non_missing),.groups = "drop")
#Host biogeographic realms as 0/1 columns (Palearctic and Nearctic merged into Holarctic)
realm_wide <- data0 %>%
  mutate(host_biorealm = trimws(as.character(host_biorealm))) %>%
  filter(!is.na(host_biorealm),host_biorealm != "",
    toupper(host_biorealm) != "NA") %>%
  distinct(host_species, host_biorealm) %>%
  mutate(host_biorealm = case_when(
      host_biorealm %in% c("Palearctic", "Palaearctic", "Nearctic") ~ "Holarctic",
      TRUE ~ host_biorealm),value = 1L) %>%
  summarise(value = max(value), .by = c(host_species, host_biorealm)) %>% pivot_wider(
    names_from = host_biorealm,values_from = value,values_fill = list(value = 0L),
    names_prefix = "realm_")
#Phylogenetic eigenvectors
ev_by_species <- data0 %>%
  group_by(host_species) %>%
  summarise(across(all_of(ev_cols), first_non_missing),.groups = "drop")
#Assemble the modelling dataset (Oceanian realm is dropped)
data_sub <- y_data %>%
  inner_join(traits_data, by = "host_species") %>%
  left_join(realm_wide, by = "host_species") %>%
  left_join(ev_by_species, by = "host_species") %>%
  mutate(across(starts_with("realm_"), ~ replace_na(.x, 0L))) %>%
  select(-any_of("realm_Oceanian"))
realm_cols <- names(data_sub)[grepl("^realm_", names(data_sub))]
#Check that all variables needed by the GAM are present
required_vars <- unique(
  c("n_oestridae_species", preds_keep, realm_cols, ev_cols))
missing_vars <- setdiff(required_vars, names(data_sub))
if (length(missing_vars) > 0L) {
  stop("Missing GAM variables: ", paste(missing_vars, collapse = ", "))
}
#Keep complete cases only, so that all candidate GAMs use the same sample
data_model <- data_sub[
  complete.cases(data_sub[, required_vars, drop = FALSE]),,
  drop = FALSE]
data_model <- droplevels(data_model)
realm_cols <- realm_cols[
  vapply(data_model[, realm_cols, drop = FALSE],
    function(x) dplyr::n_distinct(x) > 1L,
    logical(1))]
#Standardise the continuous predictors
data_model <- data_model %>%
  mutate(adult_mass_g_z = as.numeric(scale(log1p(adult_mass_g))),
    habitat_breadth_n_z = as.numeric(scale(habitat_breadth_n)),
    density_n_km2_z = as.numeric(scale(log1p(density_n_km2))),
    det_diet_breadth_n_z = as.numeric(scale(det_diet_breadth_n)),
    across(all_of(ev_cols), ~ as.numeric(scale(.x))))

#4.1: GAM BACKWARD SELECTION
#Backward selection by AIC: starting from the full model, at each step the
#predictor whose removal lowers AIC the most is dropped; the procedure stops
#when no removal improves AIC. Realms and phylogenetic eigenvectors are always retained.
#smooth terms (k = 3) for continuous traits, linear terms for categorical traits.
term_by_pred <- c(adult_mass_g = "s(adult_mass_g_z, k = 3)",
  hibernation_torpor = "hibernation_torpor",
  habitat_breadth_n = "s(habitat_breadth_n_z, k = 3)",
  fossoriality = "fossoriality",
  density_n_km2 = "s(density_n_km2_z, k = 3)",
  activity_cycle = "activity_cycle",
  det_diet_breadth_n = "s(det_diet_breadth_n_z, k = 3)",
  trophic_level = "trophic_level",
  foraging_stratum = "foraging_stratum")

#Build the GAM formula 
build_formula <- function(active_preds) {
  rhs <- c(unname(term_by_pred[active_preds]), realm_cols,
    paste0("s(", ev_cols, ", bs = 'ts')"))
  as.formula(paste("n_oestridae_species ~", paste(rhs, collapse = " + ")))
  }

#Fit the Poisson GAM 
fit_model <- function(active_preds) {
  mgcv::gam(formula = build_formula(active_preds),data = data_model,
    family = poisson(link = "log"), method = "ML", select = TRUE,
    na.action = na.fail)
  }

#Initial full model (M1) and objects to record every tested model
active_preds <- preds_keep
GAM_current <- fit_model(active_preds)
current_model_id <- "M1"
model_counter <- 1L
step <- 0L
aic_tolerance <- 1e-8
all_tested_models <- list(M1 = GAM_current)
all_model_records <- list(data.frame(model_id = "M1",parent_model_id = NA_character_,
    step = 0L, model_type = "initial", variable_dropped = NA_character_,
    predictors = paste(active_preds, collapse = " + "),
    n_predictors = length(active_preds), n = nobs(GAM_current),
    df = attr(logLik(GAM_current), "df"), logLik = as.numeric(logLik(GAM_current)),
    AIC = AIC(GAM_current), delta_AIC_current = NA_real_, decision = "Initial",
    stringsAsFactors = FALSE))

#Selection loop: fit all models dropping one predictor
repeat {
  if (length(active_preds) == 0L) {
    break
  }
  step <- step + 1L
  current_aic <- AIC(GAM_current)
  candidate_models <- setNames(
    lapply(active_preds, function(drop_pred) fit_model(setdiff(active_preds, drop_pred))),
    active_preds)
  candidate_n <- vapply(candidate_models, nobs, numeric(1))
  if (any(candidate_n != nrow(data_model))) {
    stop("Candidate GAMs were not fitted to the same fixed sample.")
  }
  
  candidate_aic <- vapply(candidate_models, AIC, numeric(1))
  best_drop <- names(which.min(candidate_aic))[1]
  best_aic <- unname(candidate_aic[best_drop])
  improves_aic <- best_aic < current_aic - aic_tolerance
  candidate_ids <- setNames(character(length(active_preds)), active_preds)
  for (drop_pred in active_preds) {
    candidate_model <- candidate_models[[drop_pred]]
    candidate_predictors <- setdiff(active_preds, drop_pred)
    model_counter <- model_counter + 1L
    model_id <- paste0("M", model_counter)
    candidate_ids[drop_pred] <- model_id
    if (drop_pred == best_drop && improves_aic) {
      decision <- "Accepted"
    } else if (drop_pred == best_drop && !improves_aic) {
      decision <- "Rejected (stop)"
    } else {
      decision <- "Not selected"
    }
    
    all_tested_models[[model_id]] <- candidate_model
    all_model_records[[length(all_model_records) + 1L]] <- data.frame(
      model_id = model_id,
      parent_model_id = current_model_id,
      step = step,
      model_type = "candidate",
      variable_dropped = drop_pred,
      predictors = if (length(candidate_predictors) > 0L) {
        paste(candidate_predictors, collapse = " + ")
      } else {
        "None"
      },
      n_predictors = length(candidate_predictors),
      n = nobs(candidate_model),
      df = attr(logLik(candidate_model), "df"),
      logLik = as.numeric(logLik(candidate_model)),
      AIC = AIC(candidate_model),
      delta_AIC_current = AIC(candidate_model) - current_aic,
      decision = decision,
      stringsAsFactors = FALSE)
  }
  
  if (!improves_aic) {
    break
  }
  
  active_preds <- setdiff(active_preds, best_drop)
  GAM_current <- candidate_models[[best_drop]]
  current_model_id <- candidate_ids[[best_drop]]
}

#Final model and tables for the Supplementary Material
GAM_final <- GAM_current
retained_preds <- active_preds
final_summary <- summary(GAM_final)
SOM_table_AIC <- bind_rows(all_model_records) %>%
  mutate(delta_AIC_best = AIC - min(AIC),AIC_rank = min_rank(AIC)) %>%
  arrange(step, AIC)
SOM_selection_path <- SOM_table_AIC %>%
  filter(decision %in% c("Initial", "Accepted", "Rejected (stop)")) %>%
  arrange(step)
p_table <- final_summary$p.table
parametric_table <- data.frame(
  component = "Parametric term",
  term = rownames(p_table),
  estimate = p_table[, 1],
  standard_error = p_table[, 2],
  statistic = p_table[, 3],
  edf = NA_real_,
  reference_df = NA_real_,
  chi_square = NA_real_,
  p_value = p_table[, 4],
  row.names = NULL)
s_table <- final_summary$s.table
smooth_table <- data.frame(
  component = "Smooth term",
  term = rownames(s_table),
  estimate = NA_real_,
  standard_error = NA_real_,
  statistic = NA_real_,
  edf = s_table[, 1],
  reference_df = s_table[, 2],
  chi_square = s_table[, 3],
  p_value = s_table[, 4],
  row.names = NULL)
SOM_table_selected_model <- bind_rows(parametric_table, smooth_table)
#Export the selection tables (Supplementary Material)
utils::write.csv(
  SOM_table_AIC,
  file.path(output_dir, "SOM_all_tested_models_AIC.csv"),
  row.names = FALSE)
utils::write.csv(
  SOM_selection_path,
  file.path(output_dir, "SOM_backward_selection_path.csv"),
  row.names = FALSE)
utils::write.csv(
  SOM_table_selected_model,
  file.path(output_dir, "SOM_selected_model_details.csv"),
  row.names = FALSE)
#Print the selected model
cat("Selected GAM:", current_model_id, "\n")
cat("Retained ecological predictors:", paste(retained_preds, collapse = ", "), "\n")
cat("Selected AIC:", AIC(GAM_final), "\n")
print(final_summary)

#MASS-DENSITY SENSITIVITY

#Model diagnostics and concurvity among smooth terms
mgcv::gam.check(GAM_final)
concurvity_full <- tryCatch(
  mgcv::concurvity(GAM_final, full = FALSE),
  error = function(e) NULL)
if (is.null(concurvity_full)) {
  focal_smooth_terms <- unname(term_by_pred[intersect(retained_preds,
        c("adult_mass_g", "habitat_breadth_n","density_n_km2", "det_diet_breadth_n"))])
  focal_concurvity_formula <- as.formula(paste("n_oestridae_species ~",
      paste(focal_smooth_terms, collapse = " + ")))
  GAM_focal_concurvity <- mgcv::gam(focal_concurvity_formula, data = data_model,
    family = poisson(link = "log"),method = "ML",select = TRUE,na.action = na.fail)
  concurvity_full <- mgcv::concurvity(GAM_focal_concurvity,full = FALSE)
}

#Adult body mass and population density allometry 

allo <- data_model %>%filter(
    is.finite(adult_mass_g),is.finite(density_n_km2),
    adult_mass_g > 0,
    density_n_km2 > 0) %>%
  mutate(log10_adult_mass = log10(adult_mass_g),log10_density = log10(density_n_km2))
allometry_model <- stats::lm(log10_density ~ log10_adult_mass,
                             data = allo)
cor_md <- stats::cor(allo$log10_adult_mass,allo$log10_density,method = "pearson")
slope_md <- unname(stats::coef(allometry_model)[2])

#Refit the selected model without adult body mass and compare AIC
if (!"adult_mass_g" %in% retained_preds) {
  stop("Adult body mass is not present in the selected model.")}
form_no_mass <- build_formula(setdiff(retained_preds, "adult_mass_g"))
GAM_no_mass <- mgcv::gam(formula = form_no_mass,data = data_model,family = poisson(link = "log"),
  method = "ML",select = TRUE,na.action = na.fail)
density_model_comparison <- data.frame(model = c("Selected GAM", "Without adult body mass"),
  df = c(attr(logLik(GAM_final), "df"),attr(logLik(GAM_no_mass), "df")),
  logLik = c(as.numeric(logLik(GAM_final)), as.numeric(logLik(GAM_no_mass))),
  AIC = c(AIC(GAM_final), AIC(GAM_no_mass)),
  delta_AIC_from_selected = c(0, AIC(GAM_no_mass) - AIC(GAM_final)),
  stringsAsFactors = FALSE)

#Host families of the species with the highest population density (top 20%),
#used to show that dense populations are mainly small rodents and lagomorphs
host_family_data <- data0 %>%
  group_by(host_species) %>%
  summarise(host_family_from_data0 = first_non_missing(host_family), .groups = "drop")
density_hosts <- data_sub %>%
  left_join(host_family_data, by = "host_species") %>%
  mutate(host_family_final = host_family_from_data0) %>%
  filter(is.finite(adult_mass_g),is.finite(density_n_km2),
         adult_mass_g > 0,density_n_km2 > 0)
density_80_threshold <- stats::quantile(density_hosts$density_n_km2,0.80,
  na.rm = TRUE,names = FALSE)
top_density_hosts <- density_hosts %>%
  filter(density_n_km2 >= density_80_threshold)

#Families considered small rodents and lagomorphs
small_mammal_families <- c("Cricetidae", "Ochotonidae", "Muridae", "Leporidae",
  "Dipodidae", "Geomyidae", "Heteromyidae")
top_family_counts <- top_density_hosts %>%
  count(host_family_final, name = "n_hosts", sort = TRUE)
#Fraction of host species hosting a single bot fly species
all_hosts <- data0 %>%
  group_by(host_species) %>%
  summarise(n_oestridae_species = n_distinct(oestridae_species_clean, na.rm = TRUE),
            .groups = "drop")
single_species_fraction <- mean(all_hosts$n_oestridae_species == 1L)

#Figure 1 ======================================================================

#Plot the partial effect of a smooth term on the expected number of bot fly species
plot_response_smooth <- function(model,data,focal_var,xlab,
    ylab = "Expected number of bot fly species",n = 200L) {
  if (focal_var == "adult_mass_g") {
    model_var <- "adult_mass_g_z"
    x <- seq(min(data[[focal_var]]), max(data[[focal_var]]), length.out = n)
    x_model <- (log1p(x) - mean(log1p(data[[focal_var]]))
   ) / stats::sd(log1p(data[[focal_var]]))
  } else if (focal_var == "density_n_km2") {
    model_var <- "density_n_km2_z"
    x <- exp(seq(log1p(min(data[[focal_var]])),log1p(max(data[[focal_var]])),
        length.out = n)) - 1
    x_model <- (log1p(x) - mean(log1p(data[[focal_var]]))
    ) / stats::sd(log1p(data[[focal_var]]))
  } else if (focal_var == "habitat_breadth_n") {
    model_var <- "habitat_breadth_n_z"
    x <- seq(min(data[[focal_var]]), max(data[[focal_var]]), length.out = n)
    x_model <- (x - mean(data[[focal_var]])) / stats::sd(data[[focal_var]])
  } else {
    stop("Unsupported focal variable: ", focal_var)
  }
newdata <- data[rep(1L, length(x)), , drop = FALSE]
  for (v in names(newdata)) {
    if (is.numeric(data[[v]])) {
      newdata[[v]] <- stats::median(data[[v]], na.rm = TRUE)
    } else if (is.factor(data[[v]])) {
      newdata[[v]] <- factor(
        levels(data[[v]])[1],
        levels = levels(data[[v]]))}}
  newdata[, intersect(realm_cols, names(newdata))] <- 0
  newdata[, intersect(ev_cols, names(newdata))] <- 0
  newdata[[focal_var]] <- x
  newdata[[model_var]] <- x_model
  pr <- stats::predict(model, newdata = newdata, type = "link", se.fit = TRUE)
  res_long <- data.frame(
    x = x,
    fit = exp(pr$fit),
    low = exp(pr$fit - 1.96 * pr$se.fit),
    high = exp(pr$fit + 1.96 * pr$se.fit))
  
ggplot(res_long, aes(x = x, y = fit)) +
    geom_ribbon(aes(ymin = low, ymax = high), fill = "grey75", alpha = 0.7) +
    geom_line(linewidth = 0.9, colour = "black") +
    geom_rug(data = data.frame(x = data[[focal_var]]),
             aes(x = x),inherit.aes = FALSE,sides = "b",alpha = 0.35) +
    labs(x = xlab, y = ylab) +
    theme_classic(base_size = 12)}

#Panels A-C: partial effects of body mass, habitat breadth and population density
pA <- plot_response_smooth(GAM_final,data_model, "adult_mass_g",
  "Adult body mass (g)") + scale_x_log10(labels = scales::label_number())
pB <- plot_response_smooth(GAM_final,data_model,"habitat_breadth_n",
  "Habitat breadth")
pC <- plot_response_smooth(GAM_final,data_model,
  "density_n_km2",
  expression("Population density (individuals km"^{-2} * ")")) + scale_x_log10(labels = scales::label_number())

#Panel D: rate ratios (exp(beta)) of biogeographic realms with 95% CI
p <- summary(GAM_final)$p.table
realm_rows <- grep("^realm_", rownames(p))
realm_df <- data.frame(
  realm = sub("^realm_", "", rownames(p)[realm_rows]),
  beta = p[realm_rows, "Estimate"],
  se = p[realm_rows, "Std. Error"],
  stringsAsFactors = FALSE) %>%
  mutate(
    lo = beta - 1.96 * se,
    hi = beta + 1.96 * se,
    RR = exp(beta),
    RRl = exp(lo),
    RRh = exp(hi),
    realm = factor(realm, levels = realm[order(RR)]))
pD <- ggplot(realm_df, aes(x = RR, y = realm)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = RRl, xmax = RRh), height = 0.15) +
  geom_point(size = 2.4) +
  labs(x = expression("Rate ratio (" * exp(beta) * ")"), y = NULL) +
  theme_classic(base_size = 12)
#Combine panels
fig <- (pA | pB) / (pC | pD) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(output_dir, "Fig1_GAM.png"), plot = fig,
  width = 10, height = 8, dpi = 300, bg = "white")

#Figure S2 =====================================================================
#Panel A: body mass-density allometry
pA <- ggplot(allo,aes(x = log10_adult_mass, y = log10_density)) +
  geom_point(shape = 21, fill = "#2F7E8D", colour = "white", alpha = 0.75) +
  geom_smooth(method = "lm", se = FALSE, colour = "#B33A3A", linewidth = 0.9) +
  labs(x = expression(log[10] * " adult body mass (g)"),
    y = expression(log[10] * " population density (individuals km"^{-2} * ")")) +
  annotate("text",x = -Inf,y = Inf,hjust = -0.05,vjust = 1.2,
           label = paste0("r = ", round(cor_md, 2),"; slope = ", round(slope_md, 2))) +
  theme_classic(base_size = 12)
# Panel B: bot fly richness vs density, small rodents/lagomorphs highlighted
density_hosts <- density_hosts %>%mutate(small_rodent_lagomorph = ifelse(
  host_family_final %in% small_mammal_families,"Small rodents and lagomorphs",
  "Other mammals"))
pB <- ggplot(density_hosts, aes(x = log10(density_n_km2), y = n_oestridae_species)) +
  geom_vline(xintercept = log10(density_80_threshold),linetype = "dotted",colour = "grey30") +
  geom_point(aes(shape = small_rodent_lagomorph, colour = small_rodent_lagomorph),
             size = 2.4,alpha = 0.8) +
  scale_shape_manual(values = c("Other mammals" = 16, "Small rodents and lagomorphs" = 17)) +
  scale_colour_manual(values = c("Other mammals" = "grey55", "Small rodents and lagomorphs" = "#B2182B")) +
  labs(x = expression(log[10] * " population density (individuals km"^{-2} * ")"),
    y = "Number of bot fly species",shape = NULL,colour = NULL) +
  theme_classic(base_size = 12) +theme(legend.position = "bottom")
fig <- (pA | pB) + plot_annotation(tag_levels = "A")
ggsave(file.path(output_dir, "FigS2_mass_density.png"), plot = fig,
  width = 10, height = 5, dpi = 300, bg = "white")


#5.FUNCTIONAL ANALYSES ========================================================

#5.1 BOT FLIES FUNCTIONAL SPACE
#Myiasis type and larval localization are excluded from the analysis
estrid_traits_unique <- data %>%
  select(oestridae_species,oestridae_genus,laying_position,laying_strategy,
    min_length_adult,max_length_adult,single_length_adult,min_length_IIIinstar_larva,
    max_length_IIIinstar_larva,single_length_IIIinstar_larva) %>%
  distinct(oestridae_species, .keep_all = TRUE) %>%
  filter(!is.na(oestridae_species),!is.na(oestridae_genus)) %>%
  mutate(oestridae_genus = factor(oestridae_genus),across(
      c(laying_position,laying_strategy),factor),across(c(
        min_length_adult,max_length_adult,single_length_adult,
        min_length_IIIinstar_larva,max_length_IIIinstar_larva,
        single_length_IIIinstar_larva),
      ~ as.numeric(gsub(",", ".", trimws(as.character(.x))))))

#Mean of the available values (min, max, single), NA if none
mean_na <- function(...) {
  m <- rowMeans(cbind(...), na.rm = TRUE)
  m[is.nan(m)] <- NA
  m
}
#Adult and third-instar larva length as the mean of min/max/single values
estrid_traits_unique <- estrid_traits_unique %>%
  mutate(
    adult_length = mean_na(min_length_adult, max_length_adult,
                           single_length_adult),
    larva_length = mean_na(min_length_IIIinstar_larva,
                           max_length_IIIinstar_larva,
                           single_length_IIIinstar_larva))
#Trait matrix for the bot fly functional space; species without adult length are excluded
trait.mat.estrids <- estrid_traits_unique %>%
  select(laying_position, laying_strategy, adult_length, larva_length)
keep_e <- !is.na(estrid_traits_unique$adult_length)
trait.mat.estrids_clean <-
  trait.mat.estrids[keep_e, , drop = FALSE]
estrid_traits_unique_clean <-
  estrid_traits_unique[keep_e, , drop = FALSE]
rownames(trait.mat.estrids_clean) <-
  estrid_traits_unique_clean$oestridae_species
#Remove traits that contain no variation and therefore cannot contribute to functional distances
informative_traits <- vapply(trait.mat.estrids_clean,
  function(x) {length(unique(x[!is.na(x)])) > 1},logical(1))
trait.mat.estrids_clean <-trait.mat.estrids_clean[  ,
    informative_traits,drop = FALSE]
#Gower distance with equal weight for all retained traits
dist.estrids <- FD::gowdis(trait.mat.estrids_clean)
#Unconstrained PCoA with Lingoes correction 
estrids.pcoa <- vegan::capscale(
  dist.estrids ~ 1,
  add = "lingoes")
traitspace_PCA_estrids <- funspace::funspace(
  estrids.pcoa,n_divisions = 100)
FD_estrids <- traitspace_PCA_estrids
plot(FD_estrids)
print(summary(FD_estrids))

#5.2 HOST FUNCTIONAL SPACE =========================================================
host_traits_unique <- data %>%
  filter(!is.na(host_species),!grepl("spp\\.", host_species)) %>%
  select(host_species,host_family,max_longevity_d,litter_size_n,maturity_d,
    weaning_age_d,dispersal_km,density_n_km2,social_group_n,fossoriality,gestation_length_d,
    trophic_level,activity_cycle,habitat_breadth_n,adult_mass_g,foraging_stratum) %>%
  distinct(host_species, .keep_all = TRUE) %>%
  mutate(host_family = factor(host_family),host_species = factor(host_species))
#Host trait matrix 
trait.mat.hosts <- host_traits_unique %>%
  select(max_longevity_d,litter_size_n,maturity_d,weaning_age_d,dispersal_km,
         density_n_km2,social_group_n,fossoriality,gestation_length_d,
         trophic_level,activity_cycle,habitat_breadth_n,adult_mass_g,foraging_stratum) %>%
  mutate(across(
      c(max_longevity_d,litter_size_n, maturity_d, weaning_age_d,
        dispersal_km,density_n_km2, social_group_n,gestation_length_d,
        habitat_breadth_n,adult_mass_g),~ as.numeric(gsub(",", ".", trimws(as.character(.x)))
      )),fossoriality = factor(fossoriality),trophic_level = factor(trophic_level),
    activity_cycle = factor(activity_cycle),foraging_stratum = factor(foraging_stratum))
#Hosts without any trait value are excluded
keep_h <- rowSums(!is.na(trait.mat.hosts)) > 0
trait.mat.hosts_clean <-
  trait.mat.hosts[keep_h, , drop = FALSE]
host_traits_unique_clean <-
  host_traits_unique[keep_h, , drop = FALSE]
rownames(trait.mat.hosts_clean) <-
  as.character(host_traits_unique_clean$host_species)
#Gower distance, PCoA with Lingoes correction and functional space (funspace) of hosts
dist.hosts <- FD::gowdis(
  trait.mat.hosts_clean)
attr(dist.hosts, "Labels") <-as.character(host_traits_unique_clean$host_species)
hosts.pcoa <- vegan::capscale(dist.hosts ~ 1,add = "lingoes")
traitspace_PCA_hosts <- funspace::funspace(hosts.pcoa,n_divisions = 100)
FD_hosts <- traitspace_PCA_hosts
print(summary(FD_hosts))
plot(FD_hosts)

#6.FUNCTIONAL-SPACE HEATMAPS ===========================================
#6.1 BOT FLIES FUNCTIONAL SPACE
estrid_species_in_space <- estrid_traits_unique_clean %>%
  pull(oestridae_species) %>%as.character() %>%trimws() %>%unique()
estrid_species_in_space <-estrid_species_in_space[
    !is.na(estrid_species_in_space) &nzchar(estrid_species_in_space)]
estrid_key <- data %>%
  filter(!is.na(oestridae_species),!is.na(myiasis_type)) %>%
  transmute(oestridae_species = trimws(as.character(oestridae_species)),myiasis_type = trimws(
      as.character(myiasis_type))) %>%
  filter(oestridae_species %in% estrid_species_in_space,
    nzchar(oestridae_species),nzchar(myiasis_type)) %>%
  distinct()
keep_levels <- estrid_key %>%
  pull(myiasis_type) %>%
  unique() %>%
  sort()
keep_levels <- keep_levels[
  !is.na(keep_levels) &
    nzchar(keep_levels)]
n_types <- length(keep_levels)

#Panel letters for Figure 4 (bot flies = A panels, hosts = B panels)
panel_letters_A <- LETTERS[
  seq(1, 2 * n_types, by = 2)]
panel_letters_B <- LETTERS[
  seq(2, 2 * n_types, by = 2)]

#PCoA coordinates of bot flies matched to myiasis type
#Extract coordinates from the PCoA
#for bot flies
coords_e <- vegan::scores(estrids.pcoa,display = "sites",choices = 1:2,scaling = "species")
coords_e <- as.data.frame(coords_e[, 1:2, drop = FALSE])
colnames(coords_e) <- c("PC1","PC2")
coords_e$oestridae_species <-
  trimws(as.character(estrid_traits_unique_clean$oestridae_species))
coords_e <- coords_e %>%
  mutate(oestridae_species = trimws(as.character(oestridae_species))) %>% 
  inner_join(estrid_key,by = "oestridae_species") %>%
  filter(myiasis_type %in% keep_levels,is.finite(PC1),is.finite(PC2)) %>%
  mutate(myiasis_type = factor(myiasis_type,levels = keep_levels))
#Functional space of bot flies by myiasis type
FD_estrids_groups <- funspace::funspace(
  x = as.matrix(
    coords_e[, c("PC1", "PC2")]),n_divisions = 100,group.vec = coords_e$myiasis_type)
#PCoA coordinates of hosts (axes 1-2), matched to host family
#for hosts
coords_h <- vegan::scores(
  hosts.pcoa,display = "sites",choices = 1:2,scaling = "species")
coords_h <- as.data.frame(coords_h[, 1:2, drop = FALSE])
colnames(coords_h) <- c("PC1","PC2")
coords_h$host_species <-rownames(coords_h)
host_key <- host_traits_unique_clean %>%
  transmute(host_species = trimws(as.character(host_species)),
    host_family = trimws(as.character(host_family))) %>%
  distinct()
coords_h <- coords_h %>%
  mutate(host_species = trimws(as.character(host_species))) %>%
  inner_join(host_key,by = "host_species") %>%
  filter(is.finite(PC1),is.finite(PC2))

#Assign host species to the myiasis types in which they are documented
#Assign host species to the documented myiasis types
fam_myiasis_pairs <- data %>%
  filter(!is.na(myiasis_type),!is.na(host_species),!is.na(host_family)) %>%
  transmute(myiasis_type = trimws(as.character(myiasis_type)),
    host_species = trimws(as.character(host_species)),host_family = trimws(
      as.character(host_family))) %>%
  filter(myiasis_type %in% keep_levels,nzchar(myiasis_type),nzchar(host_species),
    nzchar(host_family)) %>%
  distinct()
expanded <- coords_h %>%inner_join(fam_myiasis_pairs,by = c("host_species",
      "host_family")) %>%
  mutate(myiasis_type = factor(myiasis_type,levels = keep_levels))
#Functional space of hosts by myiasis type
FD_hosts_groups_shared <- funspace::funspace(
  x = as.matrix(expanded[, c("PC1", "PC2")]),
  n_divisions = 100,group.vec = expanded$myiasis_type)

#Monte Carlo test (9999 tables with fixed margins) of each genus x family cell:
#observed standardized residual vs simulated ones, p-values adjusted with Benjamini-Hochberg
B_cell <- 9999L
expected <- test$expected
n_tot <- sum(tab)
row_prop <- rowSums(tab) / n_tot
col_prop <- colSums(tab) / n_tot
denom <- sqrt(expected *
    outer(1 - row_prop,1 - col_prop))
denom[denom == 0] <- NA
obs_stdres <- (tab - expected) / denom
set.seed(123)
sim_tabs <- stats::r2dtable(B_cell,rowSums(tab),colSums(tab))
n_exceed <- matrix(0,nrow = nrow(tab),ncol = ncol(tab),dimnames = dimnames(tab))
for (sim_tab in sim_tabs) {
  sim_stdres <- (sim_tab - expected) / denom
  n_exceed <- n_exceed +(sim_stdres >= obs_stdres)
}
p_cell <- (n_exceed + 1) / (B_cell + 1)
p_adj <- matrix(p.adjust(as.vector(p_cell),method = "BH"),
  nrow = nrow(tab),ncol = ncol(tab),dimnames = dimnames(tab))

res_long <- as.data.frame(as.table(obs_stdres))
names(res_long) <- c("oestridae_genus","host_family","stdres")
p_long <- as.data.frame(as.table(p_cell))
names(p_long) <- c("oestridae_genus","host_family","p_cell")
padj_long <- as.data.frame(as.table(p_adj))
names(padj_long) <- c("oestridae_genus","host_family","p_adj")
res_long <- res_long %>%left_join(p_long,by = c(
      "oestridae_genus","host_family")) %>%
  left_join(padj_long,by = c("oestridae_genus","host_family")) %>%
  mutate(oestridae_genus = trimws(as.character(oestridae_genus)),
         host_family = trimws(as.character(host_family)))
#Genus-family pairs with significantly more associations than expected
sig_genus_family_pairs <- res_long %>%filter(stdres > 0,p_adj < 0.05) %>%
  select(oestridae_genus,host_family,stdres,p_cell,p_adj)
#Significant pairs by myiasis type; each host family is assigned a plotting symbol
sig_genus_family_myiasis <- data %>%
  filter(!is.na(oestridae_species),!is.na(oestridae_genus),!is.na(host_family),
    !is.na(myiasis_type)) %>%transmute(oestridae_species = trimws(
      as.character(oestridae_species)),oestridae_genus = trimws(
        as.character(oestridae_genus)),host_family = trimws(
          as.character(host_family)),myiasis_type = trimws(
            as.character(myiasis_type))) %>%
  filter(myiasis_type %in% keep_levels,nzchar(oestridae_species),nzchar(oestridae_genus),
    nzchar(host_family),nzchar(myiasis_type)) %>%
  distinct() %>%
  inner_join(sig_genus_family_pairs,by = c("oestridae_genus","host_family")) %>%
  distinct(myiasis_type,oestridae_genus,host_family,stdres)
all_fams_sig <- sort(unique(sig_genus_family_myiasis$host_family))
pch_values <- 0:25
fam2pch <- setNames(pch_values[seq_along(all_fams_sig)],all_fams_sig)

#Figure 4 ======================================================================
#Graphical parameters for Figure 4
cex_base       <- 1.5  
cex_axis_nums  <- 1.5    
cex_axis_title <- 1.8    
cex_contour    <- 1.3    
cex_pitch      <- 2.2    
cex_legend     <- 1.0    
#Add quantile contours (threshold, 50%, 25%) to a functional-space plot
add_quantile_contours <- function(fd, group, labcex = cex_contour) {
  q <- c(min(fd$parameters$threshold, 0.99), 0.5, 0.25)
  graphics::contour(
    x = unique(fd$parameters$evaluation_grid[, 1]),
    y = unique(fd$parameters$evaluation_grid[, 2]),
    z = fd$groups[[group]]$images$noThreshold.quantiles,
    levels = q, lwd = 1.5, lty = 1, col = "grey15",
    drawlabels = TRUE, labcex = labcex, add = TRUE)
}

#Figure 4: left column = bot flies, right column = hosts, one row per myiasis type.
#Black symbols = centroids of the host families significantly associated with the bot fly genera.
grDevices::png(file.path(output_dir, "functional_spaces.png"),
  width = 7200,height = 2800 * n_types,res = 400,bg = "white")
layout(matrix(seq_len(2 * n_types), nrow = n_types, ncol = 2, byrow = FALSE))
par(mar = c(7, 8.5, 4.5, 1.5),mgp = c(3, 1.2, 0),cex = cex_base,
  cex.axis = cex_axis_nums)
for (i in seq_along(keep_levels)) {
  myiasis_i <- keep_levels[i]
  plot(FD_estrids_groups,type = "groups",which.group = myiasis_i,
    quant.plot = FALSE,pnt = FALSE,axis.title = FALSE)
  add_quantile_contours(FD_estrids_groups, myiasis_i)
  mtext("PCoA axis 1", side = 1, line = 4.8, cex = cex_axis_title)
  mtext("PCoA axis 2", side = 2, line = 6,   cex = cex_axis_title)
  mtext(panel_letters_A[i], side = 3, adj = 0, line = 0.8, font = 2, cex = 1.8)
}

for (i in seq_along(keep_levels)) {
  myiasis_i <- keep_levels[i]
  plot(FD_hosts_groups_shared,type = "groups",which.group = myiasis_i,
       quant.plot = FALSE,pnt = FALSE,axis.title = FALSE)
  add_quantile_contours(FD_hosts_groups_shared, myiasis_i)
  fam_in_group <- sig_genus_family_myiasis %>%
    filter(myiasis_type == myiasis_i) %>%
    pull(host_family) %>%
    unique()
  df_group <- expanded %>%
    filter(myiasis_type == myiasis_i, host_family %in% fam_in_group) %>%
    distinct(host_species, .keep_all = TRUE)
  if (nrow(df_group) > 0L) {
    centroids_g <- df_group %>%
      group_by(host_family) %>%
      summarise(PC1 = mean(PC1, na.rm = TRUE),PC2 = mean(PC2, na.rm = TRUE),
        .groups = "drop") %>%
      arrange(host_family) %>%
      mutate(pch = unname(fam2pch[as.character(host_family)]))
    points(centroids_g$PC1, centroids_g$PC2,pch = centroids_g$pch,
      col = "black", bg = "black",cex = cex_pitch)
    legend("topright",legend = centroids_g$host_family,pch = centroids_g$pch,
           col = "black", pt.bg = "black",pt.cex = 1.5,cex = cex_legend,bty = "n",
      ncol = if (nrow(centroids_g) > 12) 2 else 1)
  }
  
  mtext("PCoA axis 1", side = 1, line = 4.8, cex = cex_axis_title)
  mtext("PCoA axis 2", side = 2, line = 6,   cex = cex_axis_title)
  mtext(panel_letters_B[i], side = 3, adj = 0, line = 0.8, font = 2, cex = 1.8)
}
grDevices::dev.off()


#7.REALM-LEVEL TAXONOMIC AND FUNCTIONAL RICHNESS =============================
#Realm of each host and bot fly species
realm_links <- data %>%
  transmute(host_realm_assoc = trimws(as.character(host_biorealm)),
    oestrid_realm_assoc = trimws(as.character(oestrid_biorealm)),
    host_species = clean_species_name(host_species),
    oestridae_species = clean_species_name(oestridae_species))
host_realm_data <- realm_links %>%
  filter(!is.na(host_realm_assoc),host_realm_assoc != "", host_realm_assoc != "NA",
    !is.na(host_species),host_species != "") %>%
  distinct(realm_assoc = host_realm_assoc, host_species)

estrid_realm_data <- realm_links %>%
  filter(!is.na(oestrid_realm_assoc), oestrid_realm_assoc != "",oestrid_realm_assoc != "NA",
    !is.na(oestridae_species),oestridae_species != "") %>%
  distinct(realm_assoc = oestrid_realm_assoc, oestridae_species)

#Taxonomic richness (TR) of hosts and bot flies per realm
TR_by_realm <- full_join(host_realm_data %>%group_by(realm_assoc) %>%
    summarise(hosts_TR = n_distinct(host_species), .groups = "drop"),
  estrid_realm_data %>%
    group_by(realm_assoc) %>%
    summarise(estrids_TR = n_distinct(oestridae_species), .groups = "drop"),
  by = "realm_assoc")
#PCoA coordinates of species, joined to their realm
estrid_coords_realm <- vegan::scores(estrids.pcoa,display = "sites",
  choices = 1:2) %>%
  as.data.frame()
names(estrid_coords_realm)[1:2] <- c("PC1", "PC2")
estrid_coords_realm$oestridae_species <- clean_species_name(
  rownames(estrid_coords_realm))
host_coords_realm <- vegan::scores(hosts.pcoa,display = "sites",choices = 1:2) %>%
  as.data.frame()
names(host_coords_realm)[1:2] <- c("PC1", "PC2")
host_coords_realm$host_species <- clean_species_name(rownames(host_coords_realm))
estrid_realm_data <- estrid_realm_data %>%
  inner_join(estrid_coords_realm, by = "oestridae_species")
host_realm_data <- host_realm_data %>%
  inner_join(host_coords_realm, by = "host_species")
#Functional richness (FRich) per realm
FD_estrids_realms <- funspace::funspace(
  x = as.matrix(estrid_realm_data[, c("PC1", "PC2")]),
  group.vec = factor(estrid_realm_data$realm_assoc),
  n_divisions = 100)
FD_hosts_realms <- funspace::funspace(
  x = as.matrix(host_realm_data[, c("PC1", "PC2")]),
  group.vec = factor(host_realm_data$realm_assoc),
  n_divisions = 100)
#Functional richness vectors (bot flies and hosts) per realm
estrids_FR_vector <- FD_estrids_realms$FD$groups$FRich
hosts_FR_vector <- FD_hosts_realms$FD$groups$FRich
estrids_FR_by_realm <- tibble(
  realm_assoc = names(estrids_FR_vector),
  estrids_FR = as.numeric(estrids_FR_vector))
hosts_FR_by_realm <- tibble(
  realm_assoc = names(hosts_FR_vector),
  hosts_FR = as.numeric(hosts_FR_vector))
#Realm-level table of host and bot fly richness
df_pairs <- TR_by_realm %>%
  left_join(hosts_FR_by_realm, by = "realm_assoc") %>%
  left_join(estrids_FR_by_realm, by = "realm_assoc") %>%
  arrange(realm_assoc)
#Host vs bot fly taxonomic richness across realms: negative binomial GLM (A_nb)
#and Gamma GLM (B_glm)
A_nb <- MASS::glm.nb(hosts_TR ~ estrids_TR, data = df_pairs)
B_glm <- stats::glm(hosts_TR ~ estrids_TR,
                    family = Gamma(link = "log"),
                    data = df_pairs,
                    subset = is.finite(hosts_FR) & is.finite(estrids_FR) & estrids_FR > 0)

#Realms with a single bot fly species have functional richness = 0 
df_pairs <- df_pairs %>%
  mutate(estrids_FR_plot = case_when( is.na(estrids_FR) & estrids_TR == 1 ~ 0,
      TRUE ~ estrids_FR))
#Data for Figure 5 (A: taxonomic richness; B: functional richness)
df_TR_plot <- df_pairs %>%
  filter(
    !is.na(realm_assoc),
    is.finite(hosts_TR),
    is.finite(estrids_TR) ) %>%
  transmute(realm = as.character(realm_assoc),host_richness = hosts_TR,
    parasite_richness = estrids_TR)
df_FR_plot <- df_pairs %>%
  filter(
    !is.na(realm_assoc),
    is.finite(hosts_FR),
    is.finite(estrids_FR_plot)) %>%
  transmute(realm = as.character(realm_assoc),host_richness = hosts_FR,
    parasite_richness = estrids_FR_plot)

#Figure 5 ======================================================================
realm_cols <- c("Afrotropical" = "#F8766D","Australasian" = "#D89000","Indomalayan" = "#7CAE00",
  "Neotropical" = "lightblue","Palearctic" = "#CC0066","Nearctic" = "darkblue")
# Common theme for Figure 5
fig_theme <- theme_minimal(base_size = 14) +
  theme(
    panel.grid.minor = element_blank(),
    legend.position = "none",
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 11),
    plot.tag = element_text(face = "plain", size = 12), plot.margin = margin(8, 25, 8, 8))

#Panel A: taxonomic richness
pA <- ggplot(df_TR_plot,aes(x = host_richness, y = parasite_richness, colour = realm)) +
  geom_point(size = 3.5) +
  geom_text_repel(
    aes(label = realm),colour = "black",size = 3.7,box.padding = 0.4,
    point.padding = 0.3,min.segment.length = 0,segment.colour = "grey60",
    max.overlaps = Inf,seed = 123,show.legend = FALSE) +
  scale_colour_manual(values = realm_cols, drop = FALSE) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.18))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Host taxonomic richness", y = "Bot fly taxonomic richness") +
  coord_cartesian(clip = "off") +
  fig_theme

#Panel B: functional richness
pB <- ggplot(df_FR_plot,aes(x = host_richness, y = parasite_richness, colour = realm)) +
  geom_point(size = 3.5) +
  geom_text_repel(aes(label = realm),colour = "black",size = 3.7,box.padding = 0.4,
    point.padding = 0.3,min.segment.length = 0,segment.colour = "grey60",
    max.overlaps = Inf,seed = 123,show.legend = FALSE) +
  scale_colour_manual(values = realm_cols, drop = FALSE) +
  scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.18))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Host functional richness", y = "Bot fly functional richness") +
  coord_cartesian(clip = "off") +
  fig_theme

fig <- (pA | pB) + plot_annotation(tag_levels = "A")
ggsave(file.path(output_dir, "Fig5_realm_richness.png"),plot = fig,
  width = 10,height = 5,dpi = 300,bg = "white")

#8.FUNCTIONAL DISTINCTIVENESS ================================================

#Functional distinctiveness = mean Euclidean distance of a species from all the
#others in the functional space (PCoA axes), for bot flies and hosts
dist_mat_estrids <- as.matrix(
  stats::dist(traitspace_PCA_estrids$parameters$pcs))
diag(dist_mat_estrids) <- NA_real_
estrid_distinctiveness <- rowMeans(dist_mat_estrids, na.rm = TRUE)
estrid_df <- data.frame(oestridae_species = clean_species_name(rownames(dist_mat_estrids)),
  estrid_dist = estrid_distinctiveness,
  oestridae_genus = estrid_traits_unique$oestridae_genus[
    match(clean_species_name(rownames(dist_mat_estrids)),
      clean_species_name(estrid_traits_unique$oestridae_species))],stringsAsFactors = FALSE)
dist_mat_hosts <- as.matrix(stats::dist(traitspace_PCA_hosts$parameters$pcs))
diag(dist_mat_hosts) <- NA_real_
host_distinctiveness <- rowMeans(dist_mat_hosts, na.rm = TRUE)
host_df <- data.frame(host_species = clean_species_name(rownames(dist_mat_hosts)),
  host_dist = host_distinctiveness,family = host_traits_unique$host_family[
    match(clean_species_name(rownames(dist_mat_hosts)),
      clean_species_name(host_traits_unique$host_species))],stringsAsFactors = FALSE)
#Bot fly-host associations with the distinctiveness of both partners
pairs_df1 <- data %>%
  transmute(oestridae_species = clean_species_name(oestridae_species),
    host_species = clean_species_name(host_species)) %>%
  filter(!is.na(oestridae_species), oestridae_species != "",
    !is.na(host_species), host_species != "") %>%
  distinct(oestridae_species, host_species) %>%
  left_join(estrid_df %>%
      select(oestridae_species, estrid_dist, oestridae_genus),by = "oestridae_species") %>%
  left_join(host_df %>%
      select(host_species, host_dist, host_family = family),by = "host_species")
edges <- pairs_df1 %>%
  filter(is.finite(estrid_dist),is.finite(host_dist)) %>%
  distinct(oestridae_species, host_species, .keep_all = TRUE)
#Binary bot fly x host interaction matrix
A <- xtabs(~ oestridae_species + host_species, data = edges)
A <- as.matrix(A)
A[A > 0] <- 1
#Null models: 9999 randomised matrices preserving row and column totals
set.seed(123)
null_models <- vegan::permatswap(A,method = "quasiswap",fixedmar = "both",
  mtype = "prab",times = 9999)$perm
#Helper functions for the null-model analysis:
#rank_z = standardized rank; get_overall_rho = parasite-host correlation of ranks;
#get_rho_by_myiasis = same correlation by myiasis type; get_interaction_F = Fisher-z
#heterogeneity among myiasis-specific correlations; summarise_null_* = z-score and
#permutation p-values of an observed statistic against the null distribution
clean_taxon_name <- clean_species_name
rank_z <- function(x) {
  r <- rank(x, ties.method = "average", na.last = "keep")
  as.numeric((r - mean(r, na.rm = TRUE)) / stats::sd(r, na.rm = TRUE))
}
get_overall_rho <- function(df) {
  stats::cor(df$parasite_fd_rank_z,df$host_fd_rank_z, method = "pearson",
    use = "complete.obs")
}
get_rho_by_myiasis <- function(df, myiasis_levels) {
  lapply(myiasis_levels,function(type_i) {
      tmp <- df %>% filter(as.character(myiasis_type) == type_i)
      tibble(myiasis_type = type_i,n_links = nrow(tmp),
        rho = stats::cor(tmp$parasite_fd_rank_z,tmp$host_fd_rank_z,
          method = "pearson",use = "complete.obs"))
    }) %>%
    bind_rows()
}
get_interaction_F <- function(df) {
  tmp <- get_rho_by_myiasis(df,sort(unique(as.character(df$myiasis_type)))) %>%
    filter(is.finite(rho), n_links > 3L)
  
  if (nrow(tmp) < 2L) {
    return(NA_real_)
  }
  
  tmp$rho <- pmin(pmax(tmp$rho, -1 + 1e-12), 1 - 1e-12)
  tmp$z <- atanh(tmp$rho)
  tmp$weight <- tmp$n_links - 3
  sum(tmp$weight * (tmp$z - weighted.mean(tmp$z, tmp$weight))^2)
}

summarise_null_two_sided <- function(observed, null_values) {
  null_values <- null_values[is.finite(null_values)]
  null_mean <- mean(null_values)
  null_sd <- stats::sd(null_values)
  list(null_mean = null_mean,null_sd = null_sd,
    z_score = (observed - null_mean) / null_sd,
    p_value = (sum(abs(null_values - null_mean) >= abs(observed - null_mean)) + 1
    ) / (length(null_values) + 1),
    n_permutations = length(null_values))
}

summarise_null_greater <- function(observed, null_values) {
  null_values <- null_values[is.finite(null_values)]
  null_mean <- mean(null_values)
  null_sd <- stats::sd(null_values)
  list(null_mean = null_mean,null_sd = null_sd,
    z_score = (observed - null_mean) / null_sd,
    p_value = (sum(null_values >= observed) + 1) /
      (length(null_values) + 1),
    n_permutations = length(null_values))
}

#Myiasis type of each bot fly genus
myiasis_info <- data %>%
  transmute(oestridae_genus = trimws(as.character(oestridae_genus)),
    myiasis_type = trimws(as.character(myiasis_type))) %>%
  filter(
    !is.na(oestridae_genus), oestridae_genus != "",
    !is.na(myiasis_type), myiasis_type != "") %>%
  distinct()
#Distinctiveness (and rank) of bot fly species and host species
parasite_taxa <- edges %>%
  transmute( oestridae_species = clean_taxon_name(oestridae_species),
    oestridae_genus = trimws(as.character(oestridae_genus)),
    estrid_dist = as.numeric(estrid_dist)) %>%
  filter(
    !is.na(oestridae_species), oestridae_species != "",
    !is.na(oestridae_genus), oestridae_genus != "",
    is.finite(estrid_dist)) %>%
  distinct() %>%
  left_join(myiasis_info, by = "oestridae_genus") %>%
  mutate( parasite_fd_rank = rank(estrid_dist,ties.method = "average",  na.last = "keep"),
    parasite_fd_rank_z = rank_z(estrid_dist))
host_taxa <- edges %>%
  transmute(host_species = clean_taxon_name(host_species),host_dist = as.numeric(host_dist)) %>%
  filter(!is.na(host_species), host_species != "",is.finite(host_dist)) %>%
  distinct() %>%
  mutate(
    host_fd_rank = rank(host_dist, ties.method = "average", na.last = "keep"),
    host_fd_rank_z = rank_z(host_dist))
#Observed interactions with distinctiveness of both partners
observed_edges <- edges %>%
  transmute(oestridae_species = clean_taxon_name(oestridae_species),
    host_species = clean_taxon_name(host_species)) %>%
  filter(
    !is.na(oestridae_species), oestridae_species != "",
    !is.na(host_species), host_species != "" ) %>%
  distinct()

edge_metrics_df <- observed_edges %>%
  left_join(parasite_taxa %>%
      select(oestridae_species,oestridae_genus,myiasis_type,estrid_dist,
        parasite_fd_rank,parasite_fd_rank_z),
    by = "oestridae_species" ) %>%
  left_join(host_taxa %>%
      select(host_species, host_dist, host_fd_rank, host_fd_rank_z),by = "host_species")
#Analysis dataset: myiasis types as factor, standardized ranks and joint distance from the centre
myiasis_levels <- edge_metrics_df %>%
  filter(!is.na(myiasis_type)) %>%
  pull(myiasis_type) %>%
  as.character() %>%
  unique() %>%
  sort()
analysis_edges <- edge_metrics_df %>%
  mutate(myiasis_type = factor(myiasis_type, levels = myiasis_levels)) %>%
  filter(
    !is.na(myiasis_type),
    is.finite(parasite_fd_rank_z),
    is.finite(host_fd_rank_z)) %>%
  mutate(joint_distance = sqrt(
      parasite_fd_rank_z^2 + host_fd_rank_z^2))
#Observed statistics
observed_overall_rho <- get_overall_rho(analysis_edges)
observed_rho_by_myiasis <- get_rho_by_myiasis(
  analysis_edges,myiasis_levels)
observed_interaction_F <- get_interaction_F(analysis_edges)
#Convert a null matrix back to an edge list with the same distinctiveness values
matrix_to_edges <- function(M) {
  idx <- which(M > 0, arr.ind = TRUE)
  tibble(oestridae_species = clean_taxon_name(rownames(M)[idx[, 1]]),
    host_species = clean_taxon_name(colnames(M)[idx[, 2]])) %>%
    distinct() %>%
    left_join(
      parasite_taxa %>%
        select( oestridae_species, oestridae_genus, myiasis_type, parasite_fd_rank_z),
      by = "oestridae_species" ) %>%
    left_join(host_taxa %>% select(host_species, host_fd_rank_z),by = "host_species") %>%
    mutate(myiasis_type = factor(myiasis_type, levels = myiasis_levels)) %>%
    filter(
      !is.na(myiasis_type),
      is.finite(parasite_fd_rank_z),
      is.finite(host_fd_rank_z))
}

#Statistics for each of the 9999 null matrices
null_statistics <- lapply(
  null_models,
  function(M) {
    null_edges <- matrix_to_edges(M)
    rho_by_type <- get_rho_by_myiasis(null_edges, myiasis_levels)
    rho_vector <- setNames(rho_by_type$rho, rho_by_type$myiasis_type)
    list(
      overall_rho = get_overall_rho(null_edges),
      interaction_F = get_interaction_F(null_edges),
      rho_by_myiasis = rho_vector[myiasis_levels])
  })

null_overall_rho <- vapply(null_statistics,function(x) x$overall_rho,
  numeric(1))
null_interaction_F <- vapply(null_statistics,function(x) x$interaction_F,
  numeric(1))
null_rho_by_myiasis <- vapply(
  null_statistics,function(x) unname(x$rho_by_myiasis[myiasis_levels]),
  numeric(length(myiasis_levels)))
rownames(null_rho_by_myiasis) <- myiasis_levels
#Observed vs null: overall correlation, heterogeneity among myiasis types, correlation by myiasis type
overall_null_test <- summarise_null_two_sided(
  observed_overall_rho,
  null_overall_rho)
overall_continuous_results <- tibble(
  analysis = "Overall parasite-host rank correlation",
  observed_rho = observed_overall_rho,
  null_mean_rho = overall_null_test$null_mean,
  null_sd_rho = overall_null_test$null_sd,
  z_score = overall_null_test$z_score,
  p_value = overall_null_test$p_value,
  n_permutations = overall_null_test$n_permutations)
interaction_null_test <- summarise_null_greater(
  observed_interaction_F,
  null_interaction_F)
myiasis_interaction_results <- tibble(
  analysis = "Fisher-z heterogeneity among myiasis-specific correlations",
  observed_Q = observed_interaction_F,
  df = length(myiasis_levels) - 1L,
  null_mean_Q = interaction_null_test$null_mean,
  null_sd_Q = interaction_null_test$null_sd,
  z_score = interaction_null_test$z_score,
  p_value = interaction_null_test$p_value,
  n_permutations = interaction_null_test$n_permutations)

myiasis_continuous_results <- lapply(
  myiasis_levels,
  function(type_i) {
    observed_i <- observed_rho_by_myiasis %>%
      filter(myiasis_type == type_i)
    null_i <- null_rho_by_myiasis[type_i, , drop = TRUE]
    null_test_i <- summarise_null_two_sided(observed_i$rho, null_i)
    tibble(
      myiasis_type = type_i,
      n_links = observed_i$n_links,
      observed_rho = observed_i$rho,
      null_mean_rho = null_test_i$null_mean,
      null_sd_rho = null_test_i$null_sd,
      z_score = null_test_i$z_score,
      p_value = null_test_i$p_value,
      n_permutations = null_test_i$n_permutations)
  }) %>%
  bind_rows() %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"))

#Differences in bot fly functional distinctiveness among myiasis types (Kruskal-Wallis)
#and median distinctiveness per type
kruskal_results <- stats::kruskal.test(
  estrid_dist ~ myiasis_type,
  data = parasite_taxa)
myiasis_fd_summary <- parasite_taxa %>%
  filter(!is.na(myiasis_type), is.finite(estrid_dist)) %>%
  group_by(myiasis_type) %>%
  summarise(
    n_species = n_distinct(oestridae_species),
    median_functional_distinctiveness = median(estrid_dist),
    .groups = "drop" )

#Figure 6 ======================================================================
#Reference lines for the plot
circle_df <- function(r, n = 500L) {
  theta <- seq(0, 2 * pi, length.out = n)
  tibble(
    circle_x = r * cos(theta),
    circle_y = r * sin(theta),
    radius = factor(r))
}
plot_limit <- max(analysis_edges$joint_distance, na.rm = TRUE)
radii <- pretty(c(0, plot_limit), n = 5)
radii <- radii[radii > 0 & radii <= plot_limit]
circles <- bind_rows(lapply(radii, circle_df))
#Parasite vs host distinctiveness by myiasis type
plot_myiasis_continuous <- ggplot(analysis_edges,
  aes(x = parasite_fd_rank_z, y = host_fd_rank_z)) +
  geom_path(data = circles,
    aes(x = circle_x, y = circle_y, group = radius),
    inherit.aes = FALSE,
    linetype = "dashed",
    linewidth = 0.4,
    colour = "grey60") +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey35") +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey35") +
  geom_point(aes(colour = joint_distance), alpha = 0.9, size = 2.3) +
  facet_wrap(~ myiasis_type) +
  coord_equal(
    xlim = c(-plot_limit, plot_limit),
    ylim = c(-plot_limit, plot_limit),
    expand = FALSE) +
  scale_colour_gradientn(
    colours = c("#deebf7", "#9ecae1", "#4292c6", "#2171b5", "#084594"),
    name = "Distance\nfrom centre") +
  labs(
    x = "Standardized rank of bot fly functional distinctiveness",
    y = "Standardized rank of host functional distinctiveness") +
  theme_classic() +
  theme(legend.position = "right", strip.background = element_blank())
ggsave(file.path(output_dir, "Fig6_distinctiveness.png"), plot = plot_myiasis_continuous,
  width = 10, height = 8, dpi = 300, bg = "white")
