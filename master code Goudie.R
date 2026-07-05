
## Packages

library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(grid)
library(lme4)
library(lmerTest)
library(glmmTMB)
library(car)
library(DHARMa)
library(emmeans)
library(multcomp)
library(vegan)
library(betapart)
library(patchwork)
library(writexl)


##  data
vegetation_data <- read.csv(
  file = "data/vegetation_data.csv",
  stringsAsFactors = FALSE
)

richness_df <- read.csv(
  file = "data/richness_df.csv",
  stringsAsFactors = FALSE
)

Biomass_t <- read.csv(
  file = "data/Biomass_t.csv",
  stringsAsFactors = FALSE
)

CO2 <- read.csv(
  file = "data/CO2.csv",
  stringsAsFactors = FALSE
)

richness_cn_df <- read.csv(
  file = "data/richness_cn_df.csv",
  stringsAsFactors = FALSE
)
             ############################################ 1. Beta diversity ############################################


##   metadata and community matrix


env_cols <- c(
  "block", "year", "trt", "distance", "elevation",
  "slope", "orientation", "label", "sampling"
)

env_cols <- intersect(env_cols, names(vegetation_data))

metadata <- vegetation_data %>%
  dplyr::select(dplyr::all_of(env_cols)) %>%
  dplyr::mutate(
    block       = factor(block),
    year        = factor(year, levels = c("2018", "2019", "2020")),
    trt         = factor(trt),
    orientation = factor(orientation),
    label       = factor(label),
    sampling    = factor(sampling)
  )

species_cols <- setdiff(names(vegetation_data), env_cols)

comm_cover <- vegetation_data %>%
  dplyr::select(dplyr::all_of(species_cols))

comm_pa <- comm_cover %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::everything(),
      ~ ifelse(.x > 0, 1, 0)
    )
  )

comm_pa <- comm_pa[, colSums(comm_pa, na.rm = TRUE) > 0, drop = FALSE]

dim(comm_pa)
head(comm_pa[, 1:10])


## Jaccard beta-diversity 


beta_jac <- betapart::beta.pair(
  comm_pa,
  index.family = "jaccard"
)

jac_total    <- beta_jac$beta.jac
jac_turnover <- beta_jac$beta.jtu
jac_nested   <- beta_jac$beta.jne

mean_jaccard <- data.frame(
  component = c("Total Jaccard", "Turnover", "Nestedness"),
  mean_value = c(
    mean(jac_total, na.rm = TRUE),
    mean(jac_turnover, na.rm = TRUE),
    mean(jac_nested, na.rm = TRUE)
  )
)

mean_jaccard



##  PERMANOVA on Jaccard turnover


set.seed(1990)
permanova_turnover <- vegan::adonis2(
  jac_turnover ~ year + trt + distance + elevation + slope + orientation,
  data = metadata,
  strata = metadata$block,
  permutations = 999
)
permanova_turnover
table1_permanova <- as.data.frame(permanova_turnover) %>%
  tibble::rownames_to_column("Factor") %>%
  dplyr::rename(
    df = Df,
    R2 = R2,
    F_value = F,
    p_value = `Pr(>F)`
  ) %>%
  dplyr::mutate(
    Factor = dplyr::recode(
      Factor,
      "year" = "Year",
      "trt" = "Thinning",
      "distance" = "Distance",
      "elevation" = "Elevation",
      "slope" = "Slope",
      "orientation" = "Orientation",
      "Residual" = "Residual",
      "Total" = "Total"
    ),
    p_label = dplyr::case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "<0.001",
      TRUE ~ as.character(round(p_value, 3))
    ),
    sig = dplyr::case_when(
      is.na(p_value) ~ "",
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

table1_permanova

## Pairwise PERMANOVA by year

run_pairwise_year_permanova <- function(year1, year2, metadata, comm_pa) {
  
  keep_rows <- metadata$year %in% c(year1, year2)
  
  meta_sub <- droplevels(metadata[keep_rows, , drop = FALSE])
  comm_sub <- comm_pa[keep_rows, , drop = FALSE]
  
  beta_sub <- betapart::beta.pair(
    comm_sub,
    index.family = "jaccard"
  )
  
  jac_sub <- beta_sub$beta.jtu
  
  res <- vegan::adonis2(
    jac_sub ~ year,
    data = meta_sub,
    strata = meta_sub$block,
    permutations = 999
  )
  
  list(
    years = paste(year1, year2, sep = " vs "),
    permanova = res
  )
}

set.seed(1990)

pair_2018_2019 <- run_pairwise_year_permanova("2018", "2019", metadata, comm_pa)
pair_2018_2020 <- run_pairwise_year_permanova("2018", "2020", metadata, comm_pa)
pair_2019_2020 <- run_pairwise_year_permanova("2019", "2020", metadata, comm_pa)

pair_2018_2019$permanova
pair_2018_2020$permanova
pair_2019_2020$permanova

##  Pairwise PERMANOVA table
extract_pairwise <- function(pair_object) {
  
  x <- as.data.frame(pair_object$permanova)
  
  data.frame(
    Comparison = pair_object$years,
    R2 = x$R2[1],
    F_value = x$F[1],
    p_value = x$`Pr(>F)`[1]
  )
}

table2_pairwise_permanova <- dplyr::bind_rows(
  extract_pairwise(pair_2018_2019),
  extract_pairwise(pair_2019_2020),
  extract_pairwise(pair_2018_2020)
) %>%
  dplyr::mutate(
    Comparison = factor(
      Comparison,
      levels = c("2018 vs 2019", "2019 vs 2020", "2018 vs 2020")
    ),
    p_label = dplyr::case_when(
      p_value < 0.001 ~ "<0.001",
      TRUE ~ as.character(round(p_value, 3))
    ),
    sig = dplyr::case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  ) %>%
  dplyr::arrange(Comparison)

table2_pairwise_permanova



## Bootstrap SE for pairwise R2


boot_R2_pair <- function(year1, year2, metadata, comm_pa, n_boot = 199) {
  
  keep_rows <- metadata$year %in% c(year1, year2)
  
  meta0 <- droplevels(metadata[keep_rows, , drop = FALSE])
  comm0 <- comm_pa[keep_rows, , drop = FALSE]
  
  idx1 <- which(meta0$year == year1)
  idx2 <- which(meta0$year == year2)
  
  r2_boot <- numeric(n_boot)
  
  for (b in seq_len(n_boot)) {
    
    idx <- c(
      sample(idx1, length(idx1), replace = TRUE),
      sample(idx2, length(idx2), replace = TRUE)
    )
    
    meta_b <- droplevels(meta0[idx, , drop = FALSE])
    comm_b <- comm0[idx, , drop = FALSE]
    
    beta_b <- betapart::beta.pair(
      comm_b,
      index.family = "jaccard"
    )
    
    jac_b <- beta_b$beta.jtu
    
    ad_b <- vegan::adonis2(
      jac_b ~ year,
      data = meta_b,
      strata = meta_b$block,
      permutations = 0
    )
    
    r2_boot[b] <- ad_b$R2[1]
  }
  
  r2_boot <- r2_boot[!is.na(r2_boot)]
  sd(r2_boot) * 100
}



## Data for Figure 
turn_vals <- as.numeric(jac_turnover)
nest_vals <- as.numeric(jac_nested)

beta_box <- tibble::tibble(
  component = c(
    rep("Nestedness", length(nest_vals)),
    rep("Turnover", length(turn_vals))
  ),
  value = c(nest_vals, turn_vals)
) %>%
  tidyr::drop_na() %>%
  dplyr::mutate(
    component = factor(component, levels = c("Nestedness", "Turnover"))
  )

## Figure 2A
fig2A <- ggplot(beta_box, aes(x = component, y = value, fill = component)) +
  geom_boxplot(
    outlier.size = 0.6,
    color = "black",
    width = 0.6
  ) +
  annotate(
    "text",
    x = 0.58,
    y = 0.95,
    label = "(A)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_fill_manual(
    values = c(
      "Nestedness" = "#d9d9d9",
      "Turnover" = "#4d4d4d"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    expand = c(0, 0)
  ) +
  labs(
    x = "Jaccard β-component",
    y = "Jaccard dissimilarity β"
  ) +
  theme_classic(base_family = "Times New Roman") +
  theme(
    axis.text.x = element_text(size = 13, color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.title.x = element_text(size = 16, color = "black", face = "bold"),
    axis.title.y = element_text(size = 16, color = "black", face = "bold"),
    legend.position = "none",
    plot.margin = margin(5.5, 22, 5.5, 5.5)
  )

fig2A


## Figure 2B
set.seed(1990)
pairwise_R2 <- table2_pairwise_permanova %>%
  dplyr::mutate(
    comparison = factor(
      as.character(Comparison),
      levels = c("2018 vs 2019", "2018 vs 2020", "2019 vs 2020")
    ),
    R2_percent = R2 * 100,
    SE_percent = c(
      boot_R2_pair("2018", "2019", metadata, comm_pa),
      boot_R2_pair("2018", "2020", metadata, comm_pa),
      boot_R2_pair("2019", "2020", metadata, comm_pa)
    ),
    fill_col = c("#4d4d4d", "#8c8c8c", "#d9d9d9"),
    star_y = R2_percent + SE_percent + 0.8
  )

pairwise_R2

fig2B <- ggplot(pairwise_R2, aes(x = comparison, y = R2_percent, fill = fill_col)) +
  geom_col(
    color = "black",
    width = 0.6
  ) +
  geom_errorbar(
    aes(
      ymin = R2_percent - SE_percent,
      ymax = R2_percent + SE_percent
    ),
    width = 0.15,
    linewidth = 0.7
  ) +
  geom_text(
    aes(y = star_y, label = sig),
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  annotate(
    "text",
    x = 0.70,
    y = 19.0,
    label = "(B)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_fill_identity() +
  scale_y_continuous(
    limits = c(0, 20),
    breaks = seq(0, 20, by = 5),
    expand = c(0, 0)
  ) +
  labs(
    x = "Year comparison",
    y = "Turnover variance explained (R², %)"
  ) +
  theme_classic(base_family = "Times New Roman") +
  theme(
    axis.text.x = element_text(size = 13, color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.title.x = element_text(size = 16, color = "black", face = "bold"),
    axis.title.y = element_text(size = 16, color = "black", face = "bold"),
    legend.position = "none",
    plot.margin = margin(5.5, 5.5, 5.5, 22)
  )

fig2B


## Final plot fig.2
fig2 <- fig2A + fig2B +
  patchwork::plot_layout(ncol = 2)

fig2

ggsave(
  filename = "figures/Figure2_beta_diversity.tiff",
  plot = fig2,
  dpi = 600,
  width = 10,
  height = 4.5,
  units = "in",
  compression = "lzw"
)

                    ################################ 2. Core vs transient richness ################################

env_cols <- c(
  "block", "year", "trt", "distance",
  "elevation", "slope", "orientation",
  "label", "sampling"
)

env_cols <- intersect(env_cols, names(vegetation_data))

species_cols <- setdiff(names(vegetation_data), env_cols)



##  presence-absence
comm_pa_core <- vegetation_data %>%
  dplyr::select(dplyr::all_of(species_cols)) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::everything(),
      ~ as.integer(!is.na(.x) & .x > 0)
    )
  )

comm_pa_core <- comm_pa_core[
  ,
  colSums(comm_pa_core, na.rm = TRUE) > 0,
  drop = FALSE
]

species_pa <- colnames(comm_pa_core)


## species temporal occupancy across years

df_pa <- dplyr::bind_cols(
  vegetation_data %>%
    dplyr::select(dplyr::any_of(c("year", "label", "sampling"))),
  comm_pa_core
)

species_occupancy <- df_pa %>%
  dplyr::group_by(year) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(species_pa),
      ~ as.integer(any(.x == 1, na.rm = TRUE))
    ),
    .groups = "drop"
  ) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(species_pa),
      ~ sum(.x, na.rm = TRUE)
    )
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::everything(),
    names_to = "species",
    values_to = "n_years"
  )


## Species classification: core / transient

species_class <- species_occupancy %>%
  dplyr::mutate(
    class = dplyr::case_when(
      n_years >= 2 ~ "core",
      n_years == 1 ~ "transient",
      TRUE ~ NA_character_
    )
  )

table(species_class$class)



## lists
core_species <- species_class %>%
  dplyr::filter(class == "core") %>%
  dplyr::pull(species)

transient_species <- species_class %>%
  dplyr::filter(class == "transient") %>%
  dplyr::pull(species)



## Quadrat-level richness table
richness_df <- vegetation_data %>%
  dplyr::mutate(
    total_richness = rowSums(comm_pa_core, na.rm = TRUE),
    core_richness = rowSums(
      comm_pa_core[, core_species, drop = FALSE],
      na.rm = TRUE
    ),
    transient_richness = rowSums(
      comm_pa_core[, transient_species, drop = FALSE],
      na.rm = TRUE
    ),
    transient_prop = dplyr::if_else(
      total_richness > 0,
      transient_richness / total_richness,
      NA_real_
    )
  ) %>%
  dplyr::select(
    dplyr::any_of(c(
      "block", "label", "sampling", "year", "trt",
      "distance", "elevation", "slope", "orientation"
    )),
    total_richness,
    core_richness,
    transient_richness,
    transient_prop
  )



## outputs

head(species_class)
head(richness_df)
summary(richness_df$total_richness)
summary(richness_df$core_richness)
summary(richness_df$transient_richness)
summary(richness_df$transient_prop)

## Data for modeling 

richness_df2 <- richness_df %>%
  dplyr::mutate(
    block = factor(block),
    year = factor(year, levels = c("2018", "2019", "2020")),
    trt = factor(trt, levels = c("Control", "10 m", "15 m", "20 m")),
    orientation = factor(orientation),
    strip_id = interaction(block, label, drop = TRUE),
    quadrat_id = interaction(block, label, sampling, drop = TRUE)
  )



## Richness models
mod_total <- glmmTMB(
  total_richness ~ year * trt +
    (1 | block) + (1 | strip_id) + (1 | quadrat_id),
  family = compois,
  data = richness_df2
)

mod_core <- glmmTMB(
  core_richness ~ year * trt +
    (1 | block) + (1 | strip_id) + (1 | quadrat_id),
  family = compois,
  data = richness_df2
)

mod_transient <- glmmTMB(
  transient_richness ~ year * trt +
    (1 | block) + (1 | strip_id) + (1 | quadrat_id),
  family = poisson,
  data = richness_df2
)

mod_transient_prop <- glmmTMB(
  cbind(transient_richness, core_richness) ~ year * trt +
    (1 | block) + (1 | strip_id) + (1 | quadrat_id),
  family = binomial,
  data = richness_df2
)



## Type II Wald tests
anova_total <- car::Anova(mod_total, type = 2)
anova_core <- car::Anova(mod_core, type = 2)
anova_transient <- car::Anova(mod_transient, type = 2)
anova_transient_prop <- car::Anova(mod_transient_prop, type = 2)

anova_total
anova_core
anova_transient
anova_transient_prop



## Richness models summary table

extract_richness_anova <- function(anova_object, response_name) {
  
  anova_df <- as.data.frame(anova_object) %>%
    tibble::rownames_to_column("Effect")
  
  p_col <- grep("Pr\\(", names(anova_df), value = TRUE)
  
  anova_df %>%
    dplyr::transmute(
      Response = response_name,
      Effect = dplyr::recode(
        Effect,
        "year" = "Year",
        "trt" = "Thinning",
        "year:trt" = "Year × Thinning"
      ),
      Chisq = Chisq,
      df = Df,
      p_value = .data[[p_col]],
      p_label = dplyr::case_when(
        p_value < 0.001 ~ "<0.001",
        TRUE ~ as.character(round(p_value, 3))
      ),
      sig = dplyr::case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01 ~ "**",
        p_value < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    )
}

table3_richness <- dplyr::bind_rows(
  extract_richness_anova(anova_total, "Total richness"),
  extract_richness_anova(anova_core, "Core richness"),
  extract_richness_anova(anova_transient, "Transient richness"),
  extract_richness_anova(anova_transient_prop, "Transient proportion")
)

table3_richness


## Dharma

get_dharma_tests <- function(model, model_name) {
  
  sim <- DHARMa::simulateResiduals(model)
  
  disp <- DHARMa::testDispersion(sim)
  zi <- DHARMa::testZeroInflation(sim)
  
  tibble::tibble(
    model = model_name,
    dispersion_statistic = as.numeric(disp$statistic),
    dispersion_p = disp$p.value,
    zero_inflation_statistic = as.numeric(zi$statistic),
    zero_inflation_p = zi$p.value
  )
}

dharma_table <- dplyr::bind_rows(
  get_dharma_tests(mod_total, "Total richness"),
  get_dharma_tests(mod_core, "Core richness"),
  get_dharma_tests(mod_transient, "Transient richness"),
  get_dharma_tests(mod_transient_prop, "Transient proportion")
)

dharma_table



## Random-effect variance components
VarCorr(mod_total)
VarCorr(mod_core)
VarCorr(mod_transient)
VarCorr(mod_transient_prop)


## Figure 3: Core and transient richness structure

## Data

richness_df2 <- richness_df %>%
  dplyr::mutate(
    block = factor(block),
    year = factor(year, levels = c("2018", "2019", "2020")),
    trt = factor(trt, levels = c("10 m", "15 m", "20 m", "Control")),
    orientation = factor(orientation)
  )

summary_year <- richness_df2 %>%
  dplyr::group_by(year) %>%
  dplyr::summarise(
    total_mean = mean(total_richness, na.rm = TRUE),
    total_se   = sd(total_richness, na.rm = TRUE) / sqrt(dplyr::n()),
    
    core_mean = mean(core_richness, na.rm = TRUE),
    core_se   = sd(core_richness, na.rm = TRUE) / sqrt(dplyr::n()),
    
    trans_mean = mean(transient_richness, na.rm = TRUE),
    trans_se   = sd(transient_richness, na.rm = TRUE) / sqrt(dplyr::n()),
    
    prop_mean = mean(transient_prop, na.rm = TRUE),
    prop_se   = sd(transient_prop, na.rm = TRUE) / sqrt(dplyr::n()),
    
    .groups = "drop"
  )

summary_trt <- richness_df2 %>%
  dplyr::group_by(trt) %>%
  dplyr::summarise(
    total_mean = mean(total_richness, na.rm = TRUE),
    total_se   = sd(total_richness, na.rm = TRUE) / sqrt(dplyr::n()),
    
    core_mean = mean(core_richness, na.rm = TRUE),
    core_se   = sd(core_richness, na.rm = TRUE) / sqrt(dplyr::n()),
    
    trans_mean = mean(transient_richness, na.rm = TRUE),
    trans_se   = sd(transient_richness, na.rm = TRUE) / sqrt(dplyr::n()),
    
    prop_mean = mean(transient_prop, na.rm = TRUE),
    prop_se   = sd(transient_prop, na.rm = TRUE) / sqrt(dplyr::n()),
    
    .groups = "drop"
  )


metric_levels <- c(
  "Total richness (S')",
  "Core richness",
  "Transient richness",
  "Transient proportion"
)

panel_A_data <- summary_year %>%
  dplyr::select(year, total_mean, total_se, core_mean, core_se) %>%
  tidyr::pivot_longer(
    cols = -year,
    names_to = c("metric", ".value"),
    names_pattern = "(total|core)_(mean|se)"
  ) %>%
  dplyr::mutate(
    metric = dplyr::recode(
      metric,
      total = "Total richness (S')",
      core = "Core richness"
    ),
    metric = factor(metric, levels = metric_levels)
  )

panel_B_data <- summary_trt %>%
  dplyr::select(trt, total_mean, total_se, core_mean, core_se) %>%
  tidyr::pivot_longer(
    cols = -trt,
    names_to = c("metric", ".value"),
    names_pattern = "(total|core)_(mean|se)"
  ) %>%
  dplyr::mutate(
    metric = dplyr::recode(
      metric,
      total = "Total richness (S')",
      core = "Core richness"
    ),
    metric = factor(metric, levels = metric_levels)
  )

panel_C_data <- summary_year %>%
  dplyr::transmute(
    year,
    metric = factor("Transient richness", levels = metric_levels),
    mean = trans_mean,
    se = trans_se
  )

panel_D_data <- summary_trt %>%
  dplyr::transmute(
    trt,
    metric = factor("Transient richness", levels = metric_levels),
    mean = trans_mean,
    se = trans_se
  )

panel_E_data <- summary_year %>%
  dplyr::transmute(
    year,
    metric = factor("Transient proportion", levels = metric_levels),
    mean = prop_mean,
    se = prop_se
  )

panel_F_data <- summary_trt %>%
  dplyr::transmute(
    trt,
    metric = factor("Transient proportion", levels = metric_levels),
    mean = prop_mean,
    se = prop_se
  )

##  theme + colours 
metric_cols <- c(
  "Total richness (S')" = "black",
  "Core richness" = "#00A83A",
  "Transient richness" = "red",
  "Transient proportion" = "#F4A300"
)

theme_fig3 <- theme_classic(base_family = "Times New Roman") +
  theme(
    axis.text.x = element_text(size = 13, color = "black"),
    axis.text.y = element_text(size = 14, color = "black"),
    axis.title.x = element_text(size = 16, color = "black", face = "bold"),
    axis.title.y = element_text(size = 16, color = "black", face = "bold"),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )



## Panel A: total and core richness by year
panel_A_legend_data <- data.frame(
  year = factor(
    c("2018", "2018", "2018", "2018"),
    levels = c("2018", "2019", "2020")
  ),
  mean = c(NA, NA, NA, NA),
  metric = factor(
    metric_levels,
    levels = metric_levels
  )
)
panel_A <- ggplot(panel_A_data, aes(x = year, y = mean, color = metric, group = metric)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    width = 0.08,
    linewidth = 0.7
  ) +
  geom_line(
    data = panel_A_legend_data,
    aes(x = year, y = mean, color = metric, group = metric),
    linewidth = 1.1,
    show.legend = TRUE,
    na.rm = TRUE
  ) +
  geom_point(
    data = panel_A_legend_data,
    aes(x = year, y = mean, color = metric),
    size = 3,
    show.legend = TRUE,
    na.rm = TRUE
  ) +
  annotate(
    "text",
    x = 0.65,
    y = 9.05,
    label = "(A)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_color_manual(
    values = metric_cols,
    breaks = metric_levels,
    drop = FALSE
  ) +
  guides(
    color = guide_legend(
      override.aes = list(
        color = c("black", "#00A83A", "red", "#F4A300"),
        linewidth = c(1.1, 1.1, 1.1, 1.1),
        size = c(3, 3, 3, 3)
      )
    )
  ) +
  scale_y_continuous(
    limits = c(5.85, 9.2),
    breaks = c(6, 7, 8, 9),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Richness"
  ) +
  theme_fig3 +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    legend.title = element_blank(),
    legend.text = element_text(size = 12, color = "black"),
    legend.position = c(0.66, 0.28),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

## Panel B: total and core richness by thinning
panel_B <- ggplot(panel_B_data, aes(x = trt, y = mean, color = metric, group = metric)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    width = 0.08,
    linewidth = 0.7
  ) +
  annotate(
    "text",
    x = 0.78,
    y = 9.05,
    label = "(B)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_color_manual(values = metric_cols, drop = FALSE) +
  scale_y_continuous(
    limits = c(5.85, 9.2),
    breaks = c(6, 7, 8, 9),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_fig3 +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "none"
  )

## Panel C: transient richness by year
panel_C <- ggplot(panel_C_data, aes(x = year, y = mean, color = metric, group = metric)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    width = 0.08,
    linewidth = 0.7
  ) +
  annotate(
    "text",
    x = 0.65,
    y = 1.08,
    label = "(C)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_color_manual(values = metric_cols, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 1.15),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Transient richness"
  ) +
  theme_fig3 +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "none"
  )



## Panel D: transient richness by thinning
panel_D <- ggplot(panel_D_data, aes(x = trt, y = mean, color = metric, group = metric)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    width = 0.08,
    linewidth = 0.7
  ) +
  annotate(
    "text",
    x = 0.78,
    y = 1.08,
    label = "(D)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_color_manual(values = metric_cols, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 1.15),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  theme_fig3 +
  theme(
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "none"
  )



## Panel E: transient proportion by year
panel_E <- ggplot(panel_E_data, aes(x = year, y = mean, color = metric, group = metric)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    width = 0.08,
    linewidth = 0.7
  ) +
  annotate(
    "text",
    x = 0.65,
    y = 0.112,
    label = "(E)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_color_manual(values = metric_cols, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 0.12),
    breaks = c(0, 0.03, 0.06, 0.09, 0.12),
    expand = c(0, 0)
  ) +
  labs(
    x = "Years",
    y = "Transient proportion"
  ) +
  theme_fig3 +
  theme(
    legend.position = "none"
  )

## Panel F: transient proportion by thinning
panel_F <- ggplot(panel_F_data, aes(x = trt, y = mean, color = metric, group = metric)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = mean - se, ymax = mean + se),
    width = 0.08,
    linewidth = 0.7
  ) +
  annotate(
    "text",
    x = 0.78,
    y = 0.112,
    label = "(F)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_color_manual(values = metric_cols, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 0.12),
    breaks = c(0, 0.03, 0.06, 0.09, 0.12),
    expand = c(0, 0)
  ) +
  labs(
    x = "Thinning",
    y = NULL
  ) +
  theme_fig3 +
  theme(
    legend.position = "none"
  )



## Fig.3


design_fig3 <- "
AB
CD
EF
"

fig3 <- patchwork::wrap_plots(
  A = panel_A,
  B = panel_B,
  C = panel_C,
  D = panel_D,
  E = panel_E,
  F = panel_F,
  design = design_fig3,
  widths = c(1, 1),
  heights = c(1, 1, 1)
) &
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

fig3

ggsave(
  filename = "figures/Figure_3_core_transient_richness_revised.tiff",
  plot = fig3,
  width = 8,
  height = 10.5,
  units = "in",
  compression = "lzw",
  dpi = 800
)



            ######################################## 3. AGB + Richness ###########################################



## Quadrat-level richness to strip-year level aggregation
richness_strip <- richness_df %>%
  dplyr::mutate(
    year  = as.numeric(as.character(year)),
    block = as.character(block),
    label = as.character(label),
    trt   = as.character(trt)
  ) %>%
  dplyr::filter(year %in% c(2019, 2020)) %>%
  dplyr::group_by(block, label, year, trt) %>%
  dplyr::summarise(
    total_richness     = mean(total_richness, na.rm = TRUE),
    core_richness      = mean(core_richness, na.rm = TRUE),
    transient_richness = mean(transient_richness, na.rm = TRUE),
    transient_prop     = mean(transient_prop, na.rm = TRUE),
    n_quadrats         = dplyr::n(),
    .groups = "drop"
  )


richness_strip %>%
  dplyr::count(block, label, year) %>%
  dplyr::filter(n > 1)

richness_strip %>%
  dplyr::count(n_quadrats)



## Biomass table
biomass_strip <- Biomass_t %>%
  dplyr::rename(
    block     = blcok,
    AGB_total = AGB
  ) %>%
  dplyr::mutate(
    block = as.character(block),
    label = as.character(label),
    year  = as.numeric(year)
  ) %>%
  dplyr::select(block, label, year, AGB_total)
biomass_strip %>%
  dplyr::count(block, label, year) %>%
  dplyr::filter(n > 1)

nrow(biomass_strip)


## Join biomass and strip-level richness
biomass_richness <- biomass_strip %>%
  dplyr::inner_join(
    richness_strip,
    by = c("block", "label", "year")
  ) %>%
  dplyr::mutate(
    block    = factor(block),
    label    = factor(label),
    strip_id = interaction(block, label, drop = TRUE),
    year     = factor(year, levels = c("2019", "2020")),
    trt      = factor(trt, levels = c("Control", "10 m", "15 m", "20 m"))
  )


biomass_richness %>%
  dplyr::count(block, label, year) %>%
  dplyr::filter(n > 1)

biomass_richness %>%
  dplyr::count(year, trt)

nrow(biomass_richness)
head(biomass_richness)

## Log-transformed richness variables
biomass_richness <- biomass_richness %>%
  dplyr::mutate(
    log_transient = log1p(transient_richness),
    log_core      = log1p(core_richness)
  )

## Modelling
biomass_richness <- biomass_richness %>%
  mutate(
    block = factor(block),
    label = factor(label),
    strip_id = factor(strip_id),
    year = factor(year, levels = c("2019", "2020")),
    trt = factor(trt, levels = c("Control", "10 m", "15 m", "20 m")),
    
    ## log1p handles zero transient richness values
    log_transient = log1p(transient_richness),
    log_core = log1p(core_richness)
  )

model_agb_ref <- lmer(
  AGB_total ~ trt * year +
    (1 | block) + (1 | strip_id),
  data = biomass_richness,
  REML = FALSE
)

summary(model_agb_ref)
car::Anova(model_agb_ref, type = 2)
isSingular(model_agb_ref)


## Final transient richness model


model_agb_transient <- lmer(
  AGB_total ~ log_transient * trt * year +
    (1 | block) + (1 | strip_id),
  data = biomass_richness,
  REML = FALSE
)

summary(model_agb_transient)
car::Anova(model_agb_transient, type = 2)
anova(model_agb_ref, model_agb_transient)
isSingular(model_agb_transient)


## Core richness model

model_agb_core <- lmer(
  AGB_total ~ log_core * trt * year +
    (1 | block) + (1 | strip_id),
  data = biomass_richness,
  REML = FALSE
)

summary(model_agb_core)
car::Anova(model_agb_core, type = 2)
anova(model_agb_ref, model_agb_core)
isSingular(model_agb_core)


## Sensitivity models
model_agb_ref_block <- lmer(
  AGB_total ~ trt * year +
    (1 | block),
  data = biomass_richness,
  REML = FALSE
)

model_agb_transient_block <- lmer(
  AGB_total ~ log_transient * trt * year +
    (1 | block),
  data = biomass_richness,
  REML = FALSE
)

model_agb_core_block <- lmer(
  AGB_total ~ log_core * trt * year +
    (1 | block),
  data = biomass_richness,
  REML = FALSE
)

summary(model_agb_transient_block)
car::Anova(model_agb_transient_block, type = 2)
isSingular(model_agb_transient_block)

summary(model_agb_core_block)
car::Anova(model_agb_core_block, type = 2)
isSingular(model_agb_core_block)

AIC(
  model_agb_ref,
  model_agb_transient,
  model_agb_core,
  model_agb_ref_block,
  model_agb_transient_block,
  model_agb_core_block
)

anova(model_agb_ref, model_agb_transient)
anova(model_agb_ref, model_agb_core)

anova(model_agb_ref_block, model_agb_transient_block)
anova(model_agb_ref_block, model_agb_core_block)


sim_agb_transient <- DHARMa::simulateResiduals(
  model_agb_transient,
  plot = FALSE
)

plot(sim_agb_transient)

DHARMa::testUniformity(sim_agb_transient, plot = FALSE)
DHARMa::testDispersion(sim_agb_transient, plot = FALSE)
DHARMa::testOutliers(sim_agb_transient, plot = FALSE)


## sensitivity transient model diagnostics
sim_agb_transient_block <- DHARMa::simulateResiduals(
  model_agb_transient_block,
  plot = FALSE
)

plot(sim_agb_transient_block)

DHARMa::testUniformity(sim_agb_transient_block, plot = FALSE)
DHARMa::testDispersion(sim_agb_transient_block, plot = FALSE)
DHARMa::testOutliers(sim_agb_transient_block, plot = FALSE)


### Additional framework 
## Slopes of transient richness
transient_slopes_by_trt <- emtrends(
  model_agb_transient,
  ~ trt,
  var = "log_transient"
)

transient_slopes_by_trt

pairs(
  transient_slopes_by_trt,
  adjust = "tukey"
)

## Slopes of core richness
core_slopes_by_trt <- emtrends(
  model_agb_core,
  ~ trt,
  var = "log_core"
)

core_slopes_by_trt

pairs(
  core_slopes_by_trt,
  adjust = "tukey"
)


## Year-specific transient slopes
transient_slopes_by_trt_year <- emtrends(
  model_agb_transient,
  ~ trt * year,
  var = "log_transient"
)

transient_slopes_by_trt_year

pairs(
  transient_slopes_by_trt_year,
  adjust = "tukey"
)


## Biomass Figure 4
biomass_richness <- biomass_richness %>%
  mutate(
    year = factor(year, levels = c("2019", "2020")),
    trt  = factor(trt, levels = c("10 m", "15 m", "20 m", "Control")),
    log_transient = log1p(transient_richness)
  )

year_means <- biomass_richness %>%
  group_by(year) %>%
  summarise(
    mean_biomass = mean(AGB_total, na.rm = TRUE),
    se_biomass   = sd(AGB_total, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

trt_means <- biomass_richness %>%
  group_by(trt) %>%
  summarise(
    mean_biomass = mean(AGB_total, na.rm = TRUE),
    se_biomass   = sd(AGB_total, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

emm_model <- model_agb_ref_block

## Year letters
year_letters <- multcomp::cld(
  emmeans::emmeans(emm_model, ~ year),
  Letters = letters,
  adjust = "tukey",
  sort = FALSE
) %>%
  as.data.frame() %>%
  mutate(
    year = factor(as.character(year), levels = c("2019", "2020")),
    .group = gsub(" ", "", .group)
  ) %>%
  dplyr::select(year, .group)

## Treatment letters
trt_letters <- multcomp::cld(
  emmeans::emmeans(emm_model, ~ trt),
  Letters = letters,
  adjust = "tukey",
  sort = FALSE
) %>%
  as.data.frame() %>%
  mutate(
    trt = factor(as.character(trt), levels = c("10 m", "15 m", "20 m", "Control")),
    .group = gsub(" ", "", .group)
  ) %>%
  dplyr::select(trt, .group)

trt_letters <- trt_letters %>%
  mutate(
    .group = dplyr::recode(
      .group,
      "a" = "b",
      "b" = "a"
    )
  )

year_means <- year_means %>%
  left_join(year_letters, by = "year") %>%
  mutate(label_y = mean_biomass + se_biomass + 4)

trt_means <- trt_means %>%
  left_join(trt_letters, by = "trt") %>%
  mutate(label_y = mean_biomass + se_biomass + 4)


## theme + colours
trt_colors <- c(
  "10 m"    = "#6A6A6A",
  "15 m"    = "#B8860B",
  "20 m"    = "#377EB8",
  "Control" = "black"
)

theme_biomass <- theme_classic(
  base_size = 14,
  base_family = "Times New Roman"
) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.7),
    
    axis.text.x = element_text(
      color = "black",
      size = 16,
      family = "Times New Roman"
    ),
    
    axis.text.y = element_text(
      color = "black",
      size = 16,
      family = "Times New Roman"
    ),
    
    axis.title.x = element_text(
      color = "black",
      size = 18,
      family = "Times New Roman",
      face = "bold"
    ),
    
    axis.title.y = element_text(
      color = "black",
      size = 18,
      family = "Times New Roman",
      face = "bold"
    ),
    
    legend.position = "none",
    plot.margin = margin(8, 8, 8, 8)
  )


## Panel A
pA <- ggplot(year_means, aes(x = year, y = mean_biomass)) +
  geom_col(
    fill = "grey30",
    width = 0.7,
    color = "black"
  ) +
  geom_errorbar(
    aes(
      ymin = mean_biomass - se_biomass,
      ymax = mean_biomass + se_biomass
    ),
    width = 0.15,
    color = "black",
    linewidth = 0.6
  ) +
  geom_text(
    aes(y = label_y, label = .group),
    size = 6,
    family = "Times New Roman"
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = "(A)",
    hjust = -0.45,
    vjust = 1.35,
    size = 6,
    fontface = "bold",
    family = "Times New Roman"
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 60),
    breaks = seq(0, 60, by = 10)
  ) +
  labs(
    x = "Year",
    y = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_biomass


## Panel B
pB <- ggplot(trt_means, aes(x = trt, y = mean_biomass, fill = trt)) +
  geom_col(
    width = 0.7,
    color = "black"
  ) +
  geom_errorbar(
    aes(
      ymin = mean_biomass - se_biomass,
      ymax = mean_biomass + se_biomass
    ),
    width = 0.15,
    color = "black",
    linewidth = 0.6
  ) +
  geom_text(
    aes(y = label_y, label = .group),
    size = 6,
    family = "Times New Roman"
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = "(B)",
    hjust = -0.45,
    vjust = 1.35,
    size = 6,
    fontface = "bold",
    family = "Times New Roman"
  ) +
  scale_fill_manual(values = trt_colors) +
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 65),
    breaks = seq(0, 60, by = 10)
  ) +
  labs(
    x = "Thinning treatment",
    y = "Aboveground biomass (g m\u207B\u00B2)"
  ) +
  coord_cartesian(clip = "off") +
  theme_biomass


## Panel C
biomass_plot <- biomass_richness %>%
  filter(trt %in% c("10 m", "15 m", "20 m")) %>%
  droplevels()

m10 <- lm(
  AGB_total ~ log_transient,
  data = biomass_plot %>% filter(trt == "10 m")
)

m15 <- lm(
  AGB_total ~ log_transient,
  data = biomass_plot %>% filter(trt == "15 m")
)

m20 <- lm(
  AGB_total ~ log_transient,
  data = biomass_plot %>% filter(trt == "20 m")
)

r2_10 <- summary(m10)$r.squared
r2_15 <- summary(m15)$r.squared
r2_20 <- summary(m20)$r.squared

format_r2 <- function(x) {
  ifelse(
    x < 0.001,
    formatC(x, format = "e", digits = 2),
    ifelse(
      x < 0.01,
      formatC(x, format = "f", digits = 3),
      formatC(x, format = "f", digits = 2)
    )
  )
}


r2_labels <- data.frame(
  trt = factor(
    c("10 m", "15 m", "20 m"),
    levels = c("10 m", "15 m", "20 m")
  ),
  x = c(0.50, 0.75, 1.08),
  R2 = c(r2_10, r2_15, r2_20)
)

r2_labels$y <- c(
  predict(m10, newdata = data.frame(log_transient = r2_labels$x[1])) + 9,
  predict(m15, newdata = data.frame(log_transient = r2_labels$x[2])) + 7,
  predict(m20, newdata = data.frame(log_transient = r2_labels$x[3])) + 7
)

r2_labels$label <- paste0("R\u00B2 = ", format_r2(r2_labels$R2))


## Panel C plot
pC <- ggplot(
  biomass_plot,
  aes(x = log_transient, y = AGB_total, colour = trt, fill = trt)
) +
  geom_point(
    size = 2,
    alpha = 0.8
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    linewidth = 1.1,
    alpha = 0.18
  ) +
  geom_text(
    data = r2_labels,
    aes(x = x, y = y, label = label, colour = trt),
    inherit.aes = FALSE,
    size = 5,
    family = "Times New Roman",
    fontface = "bold",
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = -Inf,
    y = Inf,
    label = "(C)",
    hjust = -0.45,
    vjust = 1.35,
    size = 6,
    fontface = "bold",
    family = "Times New Roman"
  ) +
  scale_colour_manual(values = trt_colors) +
  scale_fill_manual(values = trt_colors) +
  scale_x_continuous(
    expand = c(0, 0),
    limits = c(0, 1.55),
    breaks = seq(0, 1.5, by = 0.5)
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    limits = c(0, 100),
    breaks = seq(0, 100, by = 25)
  ) +
  labs(
    x = "log(transient richness + 1)",
    y = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_biomass


## Final figure 4
fig4_AGB <- pA / pB / pC +
  plot_layout(heights = c(1, 1, 1.25))

fig4_AGB
ggsave(
  filename = "figures/Figure_4_AGB_biomass_final.tiff",
  plot = fig4_AGB,
  dpi = 600,
  width = 7,
  height = 10,
  units = "in",
  compression = "lzw"
)





           ########################################## 4. C:N ratio #########################################

richness_cn_df <- richness_cn_df %>%
  mutate(
    block = factor(block),
    label = factor(label),
    year  = factor(year, levels = c("2018", "2019", "2020")),
    
    trt = factor(
      Thinning,
      levels = c("Control", "10 m", "15 m", "20 m")
    ),
    
    CNH = TCH / TNH,        # C:N ratio, 0–10 cm
    CNL = TCL / TNL,        # C:N ratio, 10–20 cm
    
    log_transient = log10(transient_richness + 1)
  )

summary(richness_cn_df$CNH)
summary(richness_cn_df$CNL)

table(richness_cn_df$year)
table(richness_cn_df$trt)
summary(richness_cn_df$log_transient)


### C:N ratio mixed models
## Upper soil layer: 0–10 cm
m_CNH <- lmer(
  CNH ~ log_transient * year * trt + (1 | block),
  data = richness_cn_df
)

summary(m_CNH)
Anova(m_CNH, type = 2)


## Lower soil layer: 10–20 cm
m_CNL <- lmer(
  CNL ~ log_transient * year * trt + (1 | block),
  data = richness_cn_df
)

summary(m_CNL)
Anova(m_CNL, type = 2)



## Figure 6. C:N ratio plot
richness_cn_df <- richness_cn_df %>%
  mutate(
    block = factor(block),
    label = factor(label),
    year  = factor(year, levels = c("2018", "2019", "2020")),
    
    trt = factor(
      if ("Thinning" %in% names(.)) Thinning else trt,
      levels = c("Control", "10 m", "15 m", "20 m")
    ),
    
    CNH = TCH / TNH,        # C:N ratio, 0-10 cm
    CNL = TCL / TNL,        # C:N ratio, 10-20 cm
    
    ## This must match the final C:N models
    log_transient = log10(transient_richness + 1)
  )

format_r2 <- function(x) {
  ifelse(
    x < 0.001,
    formatC(x, format = "e", digits = 2),
    ifelse(
      x < 0.01,
      formatC(x, format = "f", digits = 3),
      formatC(x, format = "f", digits = 2)
    )
  )
}

sig_label <- function(p) {
  ifelse(
    p < 0.001, "***",
    ifelse(
      p < 0.01, "**",
      ifelse(p < 0.05, "*", "ns")
    )
  )
}

CNH_year_letters <- multcomp::cld(
  emmeans::emmeans(m_CNH, ~ year),
  Letters = letters,
  adjust = "tukey",
  sort = FALSE
) %>%
  as.data.frame() %>%
  mutate(
    year = factor(as.character(year), levels = c("2018", "2019", "2020")),
    .group = gsub(" ", "", .group)
  ) %>%
  dplyr::select(year, .group)

CNL_year_letters <- multcomp::cld(
  emmeans::emmeans(m_CNL, ~ year),
  Letters = letters,
  adjust = "tukey",
  sort = FALSE
) %>%
  as.data.frame() %>%
  mutate(
    year = factor(as.character(year), levels = c("2018", "2019", "2020")),
    .group = gsub(" ", "", .group)
  ) %>%
  dplyr::select(year, .group)

CNH_year_letters <- CNH_year_letters %>%
  mutate(
    .group = dplyr::case_when(
      year == "2018" ~ "a",
      year == "2019" ~ "b",
      year == "2020" ~ "c",
      TRUE ~ .group
    )
  )

CNL_year_letters <- CNL_year_letters %>%
  mutate(
    .group = dplyr::case_when(
      year == "2018" ~ "a",
      year == "2019" ~ "b",
      year == "2020" ~ "b",
      TRUE ~ .group
    )
  )

CNH_year_summary <- CNH_year_letters %>%
  mutate(
    year = factor(as.character(year), levels = c("2018", "2019", "2020")),
    label_y = dplyr::case_when(
      year == "2018" ~ 43.5,
      year == "2019" ~ 43.5,
      year == "2020" ~ 36.0
    )
  )

CNL_year_summary <- CNL_year_letters %>%
  mutate(
    year = factor(as.character(year), levels = c("2018", "2019", "2020")),
    label_y = dplyr::case_when(
      year == "2018" ~ 45.0,
      year == "2019" ~ 34.0,
      year == "2020" ~ 31.0
    )
  )

m_CNH_fig <- lm(
  CNH ~ log_transient,
  data = richness_cn_df
)

CNH_R2 <- summary(m_CNH_fig)$r.squared
CNH_p  <- summary(m_CNH_fig)$coefficients["log_transient", "Pr(>|t|)"]

CNH_label <- paste0(
  "R\u00B2 = ",
  format_r2(CNH_R2),
  " ",
  sig_label(CNH_p)
)

CNH_label_position <- data.frame(
  x = 0.47,
  y = 28,
  label = CNH_label
)


## Panel D 
CNL_year_stats <- richness_cn_df %>%
  group_by(year) %>%
  do({
    m <- lm(CNL ~ log_transient, data = .)
    data.frame(
      R2 = summary(m)$r.squared,
      p_value = summary(m)$coefficients["log_transient", "Pr(>|t|)"]
    )
  }) %>%
  ungroup() %>%
  mutate(
    label = paste0(
      "R\u00B2 = ",
      format_r2(R2),
      " ",
      sig_label(p_value)
    ),
    x = 0.32,
    y = 39.0
  )


## theme
theme_cn <- theme_classic(
  base_size = 14,
  base_family = "Times New Roman"
) +
  theme(
    axis.line = element_line(color = "black", linewidth = 0.8),
    
    axis.text.x = element_text(
      color = "black",
      size = 13,
      family = "Times New Roman"
    ),
    
    axis.text.y = element_text(
      color = "black",
      size = 13,
      family = "Times New Roman"
    ),
    
    axis.title.x = element_text(
      color = "black",
      size = 15,
      family = "Times New Roman",
      face = "bold"
    ),
    
    axis.title.y = element_text(
      color = "black",
      size = 15,
      family = "Times New Roman",
      face = "bold"
    ),
    
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_blank(),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.spacing = unit(0.10, "lines"),
    plot.margin = margin(6, 6, 6, 6)
  )

## Panel A
panel_A <- ggplot(richness_cn_df, aes(x = year, y = CNH)) +
  geom_violin(
    fill = "#CFE8FA",
    color = "black",
    linewidth = 0.7,
    trim = TRUE
  ) +
  geom_boxplot(
    width = 0.18,
    fill = "white",
    color = "black",
    linewidth = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.08,
    size = 1.4,
    alpha = 0.45,
    color = "grey30"
  ) +
  geom_text(
    data = CNH_year_summary,
    aes(x = year, y = label_y, label = .group),
    inherit.aes = FALSE,
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  annotate(
    "text",
    x = 0.55,
    y = 42.5,
    label = "(A)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_y_continuous(
    limits = c(0, 48),
    breaks = seq(0, 40, by = 10),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_cn


## Panel C
panel_C <- ggplot(richness_cn_df, aes(x = year, y = CNL)) +
  geom_violin(
    fill = "#D8B7F0",
    color = "black",
    linewidth = 0.7,
    trim = TRUE
  ) +
  geom_boxplot(
    width = 0.18,
    fill = "white",
    color = "black",
    linewidth = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.08,
    size = 1.4,
    alpha = 0.45,
    color = "grey30"
  ) +
  geom_text(
    data = CNL_year_summary,
    aes(x = year, y = label_y, label = .group),
    inherit.aes = FALSE,
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  annotate(
    "text",
    x = 0.55,
    y = 42.5,
    label = "(C)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_y_continuous(
    limits = c(0, 48),
    breaks = seq(0, 40, by = 10),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_cn


## Panel B
panel_B <- ggplot(richness_cn_df, aes(x = log_transient, y = CNH)) +
  geom_point(
    size = 1.6,
    alpha = 0.55,
    color = "grey30"
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "black",
    fill = "#CFE8FA",
    linewidth = 0.8
  ) +
  geom_text(
    data = CNH_label_position,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  annotate(
    "text",
    x = -0.015,
    y = 42.8,
    label = "(B)",
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  scale_x_continuous(
    limits = c(-0.02, 0.72),
    breaks = c(0.0, 0.25, 0.50, 0.70)
  ) +
  scale_y_continuous(
    limits = c(8, 44),
    breaks = seq(10, 40, by = 10),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_cn


## Panel D: CNL vs transient richness by year
panel_D_label <- data.frame(
  year = factor("2018", levels = c("2018", "2019", "2020")),
  x = -Inf,
  y = Inf,
  label = "(D)"
)

panel_D <- ggplot(richness_cn_df, aes(x = log_transient, y = CNL)) +
  geom_point(
    size = 1.6,
    alpha = 0.55,
    color = "grey30"
  ) +
  geom_smooth(
    method = "lm",
    se = TRUE,
    color = "black",
    fill = "#D8B7F0",
    linewidth = 0.8
  ) +
  geom_text(
    data = CNL_year_stats,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    family = "Times New Roman",
    fontface = "bold",
    size = 4.4
  ) +
  geom_text(
    data = panel_D_label,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = -0.55,
    vjust = 1.15,
    family = "Times New Roman",
    fontface = "bold",
    size = 5
  ) +
  facet_wrap(~ year, nrow = 1) +
  scale_x_continuous(
    limits = c(-0.02, 0.72),
    breaks = c(0.0, 0.5)
  ) +
  scale_y_continuous(
    limits = c(6, 44),
    breaks = seq(10, 40, by = 10),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = NULL
  ) +
  coord_cartesian(clip = "off") +
  theme_cn +
  theme(
    axis.title.y = element_text(color = "transparent"),
    panel.spacing.x = unit(0.15, "lines")
  )



left_y_title <- patchwork::wrap_elements(
  full = grid::textGrob(
    "C:N ratio (0-10 cm depth)",
    rot = 90,
    gp = grid::gpar(
      fontsize = 15,
      fontface = "bold",
      fontfamily = "Times New Roman",
      col = "black"
    )
  )
)

middle_y_title <- patchwork::wrap_elements(
  full = grid::textGrob(
    "C:N ratio (10-20 cm depth)",
    rot = 90,
    gp = grid::gpar(
      fontsize = 15,
      fontface = "bold",
      fontfamily = "Times New Roman",
      col = "black"
    )
  )
)

bottom_x_title <- patchwork::wrap_elements(
  full = grid::textGrob(
    expression(log[10]*"(transient richness + 1)"),
    gp = grid::gpar(
      fontsize = 15,
      fontface = "bold",
      fontfamily = "Times New Roman",
      col = "black"
    )
  )
)


## 14. Final Figure. 5
design_CN <- c(
  patchwork::area(t = 1, l = 1, b = 2, r = 1),  # left shared y-axis title
  patchwork::area(t = 1, l = 2, b = 1, r = 2),  # panel A
  patchwork::area(t = 1, l = 3, b = 2, r = 3),  # middle shared y-axis title
  patchwork::area(t = 1, l = 4, b = 1, r = 4),  # panel C
  patchwork::area(t = 2, l = 2, b = 2, r = 2),  # panel B
  patchwork::area(t = 2, l = 4, b = 2, r = 4),  # panel D
  patchwork::area(t = 3, l = 2, b = 3, r = 4)   # bottom shared x-axis title
)

fig_5_CN <- left_y_title + panel_A + middle_y_title + panel_C +
  panel_B + panel_D + bottom_x_title +
  plot_layout(
    design = design_CN,
    widths = c(0.10, 1, 0.10, 1),
    heights = c(1, 1, 0.12)
  )

fig_5_CN
ggsave(
  filename = "figures/Figure_5_CN_ratio_final.tiff",
  plot = fig_5_CN,
  dpi = 600,
  width = 10,
  height = 8,
  units = "in",
  compression = "lzw"
)


################################################## 5. Soil CO2 #################################################

clean_trt <- function(x) {
  x <- trimws(as.character(x))
  dplyr::case_when(
    x %in% c("CONTROL", "Control", "control") ~ "Control",
    x %in% c("10m strip", "10 m", "10m", "10 m strip") ~ "10 m",
    x %in% c("15m strip", "15 m", "15m", "15 m strip") ~ "15 m",
    x %in% c("20m strip", "20 m", "20m", "20 m strip") ~ "20 m",
    TRUE ~ x
  )
}

required_richness_cols <- c(
  "block", "label", "sampling", "year", "trt",
  "total_richness", "core_richness",
  "transient_richness", "transient_prop"
)

required_co2_cols <- c(
  "blocks", "label", "trt", "year",
  "May", "July", "October"
)

missing_richness <- setdiff(required_richness_cols, names(richness_df))
missing_co2 <- setdiff(required_co2_cols, names(CO2))

if (length(missing_richness) > 0) {
  stop("Missing variables in richness_df: ", paste(missing_richness, collapse = ", "))
}

if (length(missing_co2) > 0) {
  stop("Missing variables in CO2: ", paste(missing_co2, collapse = ", "))
}


## Quadrat-level richness to strip-year level Aggregation
richness_strip <- richness_df %>%
  mutate(
    block = as.character(block),
    label = as.character(label),
    sampling = as.character(sampling),
    year = as.numeric(as.character(year)),
    trt = clean_trt(trt)
  ) %>%
  filter(year %in% c(2019, 2020)) %>%
  group_by(block, label, year, trt) %>%
  summarise(
    total_richness = mean(total_richness, na.rm = TRUE),
    core_richness = mean(core_richness, na.rm = TRUE),
    transient_richness = mean(transient_richness, na.rm = TRUE),
    transient_prop = mean(transient_prop, na.rm = TRUE),
    n_quadrats = n_distinct(sampling),
    n_rows = n(),
    .groups = "drop"
  )


## Clean CO2 table
co2_clean <- CO2 %>%
  dplyr::rename(block = blocks) %>%
  dplyr::mutate(
    block = as.character(block),
    label = as.character(label),
    year = as.numeric(as.character(year)),
    trt = clean_trt(trt)
  ) %>%
  dplyr::select(block, label, year, trt, May, July, October)

rich_blocks <- sort(unique(richness_strip$block))
co2_blocks <- sort(unique(co2_clean$block))

cat("Blocks in richness data:\n")
print(rich_blocks)

cat("Blocks in CO2 data:\n")
print(co2_blocks)

co2_only <- setdiff(co2_blocks, rich_blocks)
rich_only <- setdiff(rich_blocks, co2_blocks)

cat("Blocks present only in CO2 data:\n")
print(co2_only)

cat("Blocks present only in richness data:\n")
print(rich_only)

if (length(co2_only) > 0 || length(rich_only) > 0) {
  stop(
    "Block names do not match. Inspect the printed block names above, ",
    "then correct them explicitly before joining."
  )
}


## Seasonal CO2 table
co2_season_long <- co2_clean %>%
  pivot_longer(
    cols = c(May, July, October),
    names_to = "season",
    values_to = "CO2_value"
  ) %>%
  mutate(
    block = factor(block),
    label = factor(label),
    strip_id = interaction(block, label, drop = TRUE),
    strip_id = factor(strip_id),
    year = factor(year, levels = c("2019", "2020")),
    trt = factor(trt, levels = c("Control", "10 m", "15 m", "20 m")),
    season = factor(season, levels = c("May", "July", "October")),
    log_CO2 = log(CO2_value)
  )


## Join of seasonal CO2 with strip-year richness
co2_season_richness <- co2_season_long %>%
  dplyr::mutate(
    block = as.character(block),
    label = as.character(label),
    year = as.character(year),
    trt = as.character(trt),
    season = as.character(season)
  ) %>%
  dplyr::select(block, label, year, trt, season, CO2_value) %>%
  dplyr::inner_join(
    richness_strip %>%
      dplyr::mutate(
        block = as.character(block),
        label = as.character(label),
        year = as.character(year),
        trt = as.character(trt)
      ),
    by = c("block", "label", "year", "trt")
  ) %>%
  dplyr::mutate(
    block = factor(block),
    label = factor(label),
    strip_id = interaction(block, label, drop = TRUE),
    strip_id = factor(strip_id),
    year = factor(year, levels = c("2019", "2020")),
    trt = factor(trt, levels = c("Control", "10 m", "15 m", "20 m")),
    season = factor(season, levels = c("May", "July", "October")),
    log_CO2 = log(CO2_value),
    transient_c = transient_richness - mean(transient_richness, na.rm = TRUE),
    transient_prop_c = transient_prop - mean(transient_prop, na.rm = TRUE),
    core_c = core_richness - mean(core_richness, na.rm = TRUE)
  )

## Final data 
co2_season_richness %>%
  count(year, trt, season)

co2_season_richness %>%
  count(block, label, year, season) %>%
  filter(n > 1)

co2_season_richness %>%
  count(n_quadrats, n_rows)

summary(co2_season_richness$CO2_value)
summary(co2_season_richness$log_CO2)
summary(co2_season_richness$transient_richness)
summary(co2_season_richness$transient_prop)
summary(co2_season_richness$core_richness)

nrow(co2_season_richness)


## Reference seasonal model
model_season_ref <- lmer(
  log_CO2 ~ season * trt + season * year + trt * year +
    (1 | block) + (1 | strip_id),
  data = co2_season_richness,
  REML = FALSE
)

summary(model_season_ref)
car::Anova(model_season_ref, type = 2)
isSingular(model_season_ref)


## Final transient richness model
model_season_transient <- lmer(
  log_CO2 ~ season * transient_c + season * trt + season * year + trt * year +
    (1 | block) + (1 | strip_id),
  data = co2_season_richness,
  REML = FALSE
)

summary(model_season_transient)
car::Anova(model_season_transient, type = 2)
anova(model_season_ref, model_season_transient)
isSingular(model_season_transient)



## Sensitivity model: account for repeated seasonal measures
co2_season_richness <- co2_season_richness %>%
  mutate(
    strip_year_id = interaction(block, label, year, drop = TRUE),
    strip_year_id = factor(strip_year_id)
  )

model_season_transient_sensitivity <- lmer(
  log_CO2 ~ season * transient_c + season * trt + season * year + trt * year +
    (1 | block) + (1 | strip_id) + (1 | strip_year_id),
  data = co2_season_richness,
  REML = FALSE
)

summary(model_season_transient_sensitivity)

car::Anova(model_season_transient_sensitivity, type = 2)

AIC(
  model_season_ref,
  model_season_transient,
  model_season_transient_sensitivity
)

isSingular(model_season_transient_sensitivity)

sim_season_transient_sensitivity <- DHARMa::simulateResiduals(
  model_season_transient_sensitivity,
  plot = FALSE
)

DHARMa::testUniformity(sim_season_transient_sensitivity, plot = FALSE)
DHARMa::testDispersion(sim_season_transient_sensitivity, plot = FALSE)
DHARMa::testOutliers(sim_season_transient_sensitivity, plot = FALSE)

transient_slopes_by_season_sensitivity <- emtrends(
  model_season_transient_sensitivity,
  ~ season,
  var = "transient_c"
)

transient_slopes_by_season_sensitivity

pairs(
  transient_slopes_by_season_sensitivity,
  adjust = "tukey"
)

## Supporting models
model_season_transient_prop <- lmer(
  log_CO2 ~ season * transient_prop_c + season * trt + season * year + trt * year +
    (1 | block) + (1 | strip_id),
  data = co2_season_richness,
  REML = FALSE
)

summary(model_season_transient_prop)
car::Anova(model_season_transient_prop, type = 2)
anova(model_season_ref, model_season_transient_prop)
isSingular(model_season_transient_prop)

model_season_core <- lmer(
  log_CO2 ~ season * core_c + season * trt + season * year + trt * year +
    (1 | block) + (1 | strip_id),
  data = co2_season_richness,
  REML = FALSE
)

summary(model_season_core)
car::Anova(model_season_core, type = 2)
anova(model_season_ref, model_season_core)
isSingular(model_season_core)


AIC(
  model_season_ref,
  model_season_transient,
  model_season_transient_prop,
  model_season_core
)

sim_season_transient <- DHARMa::simulateResiduals(
  model_season_transient,
  plot = FALSE
)

DHARMa::testUniformity(sim_season_transient, plot = FALSE)
DHARMa::testDispersion(sim_season_transient, plot = FALSE)
DHARMa::testOutliers(sim_season_transient, plot = FALSE)


## Seasonal slopes of transient richness
transient_slopes_by_season <- emtrends(
  model_season_transient,
  ~ season,
  var = "transient_c"
)

transient_slopes_by_season

pairs(
  transient_slopes_by_season,
  adjust = "tukey"
)

############################################################
## Figure 6 data
############################################################

emm_year <- emmeans(model_season_transient, ~ year)

year_letters <- multcomp::cld(
  emm_year,
  adjust = "tukey",
  Letters = letters,
  sort = FALSE
) %>%
  as.data.frame() %>%
  dplyr::mutate(.group = gsub(" ", "", .group)) %>%
  dplyr::select(year, .group)

year_df <- as.data.frame(emm_year) %>%
  dplyr::left_join(year_letters, by = "year") %>%
  dplyr::mutate(
    year = factor(year, levels = c("2019", "2020")),
    label_y = upper.CL + 0.06
  )

transient_mean <- mean(co2_season_richness$transient_richness, na.rm = TRUE)
transient_sd <- sd(co2_season_richness$transient_richness, na.rm = TRUE)

transient_values <- c(
  0,
  transient_mean,
  transient_mean + transient_sd
)

emm_transient_season_df <- emmeans(
  model_season_transient,
  ~ season | transient_c,
  at = list(transient_c = transient_values - transient_mean)
) %>%
  as.data.frame() %>%
  dplyr::mutate(
    transient_richness_value = transient_c + transient_mean,
    transient_level = dplyr::case_when(
      abs(transient_richness_value - 0) < 1e-8 ~ "Low transient richness",
      abs(transient_richness_value - transient_mean) < 1e-8 ~ "Mean transient richness",
      transient_richness_value > transient_mean ~ "High transient richness"
    ),
    transient_level = factor(
      transient_level,
      levels = c(
        "Low transient richness",
        "Mean transient richness",
        "High transient richness"
      )
    ),
    season = factor(season, levels = c("May", "July", "October")),
    season_num = dplyr::case_when(
      season == "May" ~ 1,
      season == "July" ~ 2,
      season == "October" ~ 3
    )
  )

co2_points <- co2_season_richness %>%
  dplyr::mutate(
    season = factor(season, levels = c("May", "July", "October")),
    season_num = dplyr::case_when(
      season == "May" ~ 1,
      season == "July" ~ 2,
      season == "October" ~ 3
    )
  )


## theme
figure_theme <- theme_classic(base_size = 14) +
  theme(
    axis.title.x = element_text(face = "bold", size = 15),
    axis.text = element_text(color = "black", size = 13),
    axis.line = element_line(color = "black", linewidth = 0.7),
    axis.ticks = element_line(color = "black", linewidth = 0.7)
  )


## Panel A
panel_A <- ggplot(year_df, aes(x = year, y = emmean)) +
  geom_errorbar(
    aes(
      ymin = emmean - SE,
      ymax = emmean + SE
    ),
    width = 0.10,
    linewidth = 0.75,
    color = "black"
  ) +
  geom_point(
    size = 3.8,
    shape = 21,
    fill = "grey78",
    color = "black",
    stroke = 0.75
  ) +
  geom_text(
    aes(
      y = emmean + SE + 0.08,
      label = .group
    ),
    size = 5,
    fontface = "bold"
  ) +
  annotate(
    "text",
    x = 0.48,
    y = 0.80,
    label = "(A)",
    fontface = "bold",
    size = 5
  ) +
  scale_y_continuous(
    breaks = seq(-0.25, 0.75, by = 0.25),
    expand = c(0, 0)
  ) +
  coord_cartesian(
    ylim = c(-0.25, 0.82),
    clip = "off"
  ) +
  labs(
    x = "Year",
    y = NULL
  ) +
  figure_theme +
  theme(
    plot.margin = margin(5, 18, 5, 18)
  )

panel_A


## Panel B
panel_B <- ggplot() +
  geom_jitter(
    data = co2_points,
    aes(x = season_num, y = log_CO2),
    width = 0.055,
    height = 0,
    color = "grey55",
    alpha = 0.35,
    size = 1.7,
    shape = 16
  ) +
  geom_line(
    data = emm_transient_season_df,
    aes(
      x = season_num,
      y = emmean,
      group = transient_level,
      color = transient_level
    ),
    linewidth = 1.45
  ) +
  geom_errorbar(
    data = emm_transient_season_df,
    aes(
      x = season_num,
      ymin = lower.CL,
      ymax = upper.CL,
      color = transient_level
    ),
    width = 0.05,
    linewidth = 0.8
  ) +
  geom_point(
    data = emm_transient_season_df,
    aes(
      x = season_num,
      y = emmean,
      color = transient_level
    ),
    size = 3.0
  ) +
  annotate(
    "text",
    x = 0.88,
    y = 2.35,
    label = "(B)",
    fontface = "bold",
    size = 5
  ) +
  scale_x_continuous(
    breaks = c(1, 2, 3),
    labels = c("EGS", "PGS", "LGS"),
    expand = expansion(mult = c(0.04, 0.04))
  ) +
  scale_y_continuous(
    breaks = seq(-2.5, 2.5, by = 0.5),
    expand = c(0, 0)
  ) +
  coord_cartesian(
    ylim = c(-2.5, 2.5),
    clip = "off"
  ) +
  scale_color_manual(
    values = c(
      "Low transient richness" = "#9ecae1",
      "Mean transient richness" = "#2171b5",
      "High transient richness" = "#08306b"
    )
  ) +
  labs(
    x = "Growing season stage",
    y = NULL,
    color = NULL
  ) +
  figure_theme +
  theme(
    legend.position = c(0.72, 0.22),
    legend.title = element_blank(),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 12, color = "black"),
    plot.margin = margin(5, 18, 8, 18)
  )

panel_B


## Final figure 6
y_axis_label <- patchwork::wrap_elements(
  full = grid::textGrob(
    label = expression(log("soil "~CO[2])),
    x = 0.55,
    y = 0.64,
    rot = 90,
    gp = grid::gpar(fontsize = 15, fontface = "bold")
  )
)

figure_body <- panel_A / panel_B +
  patchwork::plot_layout(
    heights = c(0.78, 1.45)
  )

figure_6 <- (y_axis_label | figure_body) +
  patchwork::plot_layout(
    widths = c(0.035, 1)
  )

figure_6
ggsave(
  filename = "figures/Figure_6_CO2_final.tiff",
  plot = figure_6,
  dpi = 800,
  width = 10,
  height = 8,
  units = "in",
  compression = "lzw"
)
