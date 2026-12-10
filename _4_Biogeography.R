
#################################################################
 ## LINKS BETWEEN BATHY RESOLUTIONS 
#################################################################

## PAIRWISE CORRELATIONS 
# Define order
varOrder <- c("slope","roughness","VRM","aspect_N","aspect_E","profileCurvature","planCurvature")
resOrder <- c("20cm","25m")

# Set helper function
ord_levels <- function(x) {
  base <- stringr::str_extract(x, paste(varOrder, collapse = "|"))
  res  <- stringr::str_extract(x, paste(resOrder, collapse = "|"))
 idx <- base::order(
    factor(base, levels = varOrder),
    factor(res,  levels = resOrder))
    lev <- base::unique(x[idx])
  factor(x, levels = lev)}

resCorr <- meta %>%
  select(matches("^(VRM|aspect_E|aspect_N|planCurvature|profileCurvature|roughness|slope)_(20cm|25m)$")) %>%
  drop_na() %>%
  cor(method="spearman") %>%
  as.data.frame() %>%
  rownames_to_column("var1") %>%
  pivot_longer(-var1, names_to="var2", values_to="correlation") %>%
  filter(var1 < var2) %>%
  filter(
    sub(".*_(20cm|25m)$", "\\1", var1) !=
    sub(".*_(20cm|25m)$", "\\1", var2)) %>%
 arrange(desc(abs(correlation))) %>%
  filter(xor(stringr::str_detect(var1,"_25m$"), stringr::str_detect(var2,"_25m$"))) %>%
  filter(abs(correlation) > 0.10) %>%
  mutate(
    hiRes = dplyr::if_else(stringr::str_detect(var1,"_25m$"), var2, var1),
    loRes = dplyr::if_else(stringr::str_detect(var1,"_25m$"), var1, var2),
    shape = factor(dplyr::if_else(correlation >= 0,"pos","neg"), levels = c("pos","neg")),
    hiRes_ord = ord_levels(hiRes),
    loRes_ord = ord_levels(loRes)) %>%
  arrange(desc(abs(correlation)))

## PLOT: Correlations -- Fig 5a
# Export size 3.5 x 4.5
# omit roughness: colinearity with slope
resCorr %>% 
  filter(!grepl("roughness", var1)) %>%
  filter(!grepl("roughness", var2)) %>%
ggplot(aes(x = loRes_ord, y = hiRes_ord)) +
  geom_point(aes(
    shape = shape,
    color = abs(correlation),
    fill = abs(correlation),  
    size = abs(correlation)), 
  color="gray22", stroke = 0.4) +
  scale_fill_gradientn(
    colors = c("aliceblue","skyblue1","skyblue3","dodgerblue4","gray22","gray2"),
    limits = c(0, 0.8)) +
  scale_shape_manual(
    values = c("pos"=24,"neg"=25),
    labels = c("Positive","Negative")) +
  scale_size(range = c(1.4, 5.5)) +
  guides(size="none") +
  theme_classic(base_size=11) +
  theme(
    panel.grid.major = element_line(linewidth=0.1, color="gray84"),
    axis.text.x = element_text(angle=45, hjust=1),
    axis.text = element_text(size=10),
    axis.ticks.x = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank())


#################################################################
 ## DENSITY MODELLING ACROSS BATHY RESOLUTIONS 
#################################################################

## Formula for extracting stats
mvabund_stats <- function(model, model_res, model_name="Model") {
  coefs <- coef(model)
  uni_p <- model_res$uni.p
  taxa <- colnames(uni_p)
  predictors <- rownames(uni_p)
  map_dfr(taxa, function(taxon) {
    tibble(
      Taxon = str_replace_all(taxon, "\\.", " "), 
      Predictor = predictors,
      EffectSize = coefs[, taxon],
      LR = model_res$uni.test[predictors, taxon],
      Pvalue = uni_p[, taxon],
      Model = model_name)}) %>%
    mutate(
      Significance = case_when(
        Pvalue < 0.001 ~ "***",
        Pvalue < 0.01  ~ "**",
        Pvalue < 0.05  ~ "*",
        Pvalue < 0.1   ~ ".",
        TRUE ~ ""),
      Significant = Pvalue < 0.05)}

# First: high-res OFOBS bathy (scaled predictors)
predict.hires <- meta %>%
  select(depth, lat, lon, tidyselect::ends_with("_20cm")) %>%
  drop_na() %>%
  rename_with(~ stringr::str_remove(.x, "_[0-9]+(cm|m)")) %>%
  scale() %>%
  as.data.frame() %>%
  dplyr::select(-c("roughness"))

# Prepare & round counts
counts.glm <- t(counts.corr)[rownames(predict.hires), , drop=F] |>
  as.data.frame() |>
  tibble::rownames_to_column("row") |>
  mutate(across(-row, ~ ifelse(. > 0 & . < 1, 1, round(.)))) |>
  tibble::column_to_rownames("row")

# Align predictors to counts
predict.hires <- predict.hires[rownames(counts.glm), , drop=F]

# Set data
Y <- mvabund(counts.glm) 
X <- predict.hires      

# Run model (log-link by default)
mvglm.hires <- manyglm(
  Y ~ ., data = X, 
  family="negative.binomial")

# Assess model
set.seed(1)
sum.hires <- summary(mvglm.hires)
sum.hires

# Run ANOVA
set.seed(1)
mvglm.hires.out <- anova(
  mvglm.hires, p.uni="adjusted", resamp="pit.trap")
stats.hires <- mvabund_stats(
  model = mvglm.hires,
  model_res = mvglm.hires.out) %>%
  add_column(data="OFOBS")

##########################

# Ship-bathy only
predict.lowres <- meta %>%
  select(depth, lat, lon, tidyselect::ends_with("_25m")) %>%
  rename_with(~ stringr::str_remove(.x, "_[0-9]+(m)")) %>%
  drop_na() %>%
  scale() %>%
  as.data.frame() %>%
  dplyr::select(-c("roughness"))

# Prepare & round counts
counts.glm <- t(counts.corr)[rownames(predict.lowres), , drop=F] |>
  as.data.frame() |>
  tibble::rownames_to_column("row") |>
  mutate(across(-row, ~ ifelse(. > 0 & . < 1, 1, round(.)))) |>
  tibble::column_to_rownames("row")

# Align predictors to counts
predict.lowres <- predict.lowres[rownames(counts.glm), , drop=F]

# Set data
Y <- mvabund(counts.glm) 
X <- predict.lowres      

# Run model (log-link by default)
mvglm.lowres <- manyglm(
  Y ~ ., data = X, 
  family="negative.binomial")

# Assess model
set.seed(1)
sum.lowres <- summary(mvglm.lowres)
sum.lowres

# Run ANOVA
set.seed(1)
mvglm.lowres.out <- anova(
  mvglm.lowres, p.uni="adjusted", resamp="pit.trap")
stats.lowres <- mvabund_stats(
  model = mvglm.lowres,
  model_res = mvglm.lowres.out)  %>%
  add_column(data="Ship")

##########################

## PLOT: effect sizes for slope - Fig 5b
# Keep only Taxa with sigf at both resolutions 
rbind(stats.hires, stats.lowres) %>%
  filter(Significant==TRUE & Predictor=="slope") %>%
  inner_join(
    rbind(stats.hires, stats.lowres) %>%
      filter(Significant==TRUE, data=="OFOBS") %>%
      select(Taxon, Predictor, SignOFOBS = EffectSize),
    by = c("Taxon","Predictor")) %>%
  group_by(Taxon, Predictor) %>%
  filter(n() > 1) %>% 
  ungroup() %>%
mutate(
  Taxon = factor(Taxon, levels = rev(c(
  "Corals","Demosponges","Glass sponges","Ophiuroids","Sea pens")))) %>%
  filter(sign(EffectSize) == sign(SignOFOBS)) %>%
  ggplot(aes(
    x = EffectSize, y = Taxon,
    color = data, shape = data)) +
  geom_point(size = 3, position = position_dodge(width = 0.6)) +
  scale_x_continuous(
    expand=c(0.1, 0.1), n.breaks = 3.58) +
  scale_color_manual(values = c(
    "OFOBS"="deepskyblue4","Ship"="lightcoral"), name="Bathymetry") +
  scale_shape_manual(values = c(
    "OFOBS"=16,"Ship"=17), name="Bathymetry") +
  #facet_grid(.~Predictor) +
  theme_classic() + 
  theme(
    strip.text = element_text(face="bold"),
    strip.background = element_rect(fill=NA, color="black"),
    axis.ticks.y = element_blank(),
    axis.title.y = element_blank(),
    panel.grid.major = element_line(linewidth=0.2, color="gray84"))

## Summary: significance & effect size
rbind(stats.hires, stats.lowres) %>%
  filter(Significant=="TRUE" & Predictor=="slope") %>%
  select(Taxon, Predictor, data, EffectSize) %>%
  tidyr::pivot_wider(names_from = data, values_from = EffectSize) %>%
  drop_na() %>%
  mutate(diff = Ship-OFOBS, abs_diff=abs(diff)) %>%
  arrange(abs_diff)

# For SI table: community-GLM
bind_rows(
  OFOBS = as.data.frame(sum.hires$coefficients) %>%
    rownames_to_column("Predictor"),
  Ship = as.data.frame(sum.lowres$coefficients) %>%
    rownames_to_column("Predictor"), .id="Bathymetry") %>%
  filter(Predictor != "(Intercept)") %>%
  mutate(`wald value` = round(`wald value`, 2)) %>%
  write.table("./results/glmCommunity.txt", sep="\t", row.names=F, quote=F)

# For SI Table: taxon-GLM
bind_rows(stats.hires, stats.lowres) %>%
  select(data, Taxon, Predictor, LR, EffectSize, Pvalue) %>%
  filter(Predictor != "(Intercept)") %>%
  rename(Coefficient=EffectSize, p.adjusted=Pvalue, Bathymetry=data) %>%
  mutate(across(c(LR, Coefficient), ~ round(.x, 2))) %>%
  write.table("./results/glmTaxon.txt", sep="\t", row.names=F, quote=F)


#################################################################
 ## UPSCALING -- DENSITIES vs SLOPE+DEPTH
#################################################################

# Load bathy data
ps118_bathy <- rast("./envData/ps118_bathy_25m.tif")
ps118_slope <- rast("./envData/ps118_slope_25m.tif")

# Set coordinate system
crs <- crs(ps118_slope) 

# Combine bathy, depth, slope
ps118_combined <- as.data.frame(ps118_slope, xy=T, na.rm=T) %>%
  rename(ps118_slope = ps118_slope_25m) %>%
  mutate(depth = terra::extract(
  ps118_bathy, vect(., geom = c("x","y"), crs=crs))[, 2])

####################################################

# Scale for GAM 
predGam <- meta %>%
  select(c("slope_25m","depth","lat","lon")) %>%
  rename_with(~ str_remove(.x, "_.*")) %>%
  drop_na() %>%
  scale() %>% 
  as.data.frame()

# Prepare & round counts; join slope
# Calculate taxa with slope and/or depth significance OFOBS+ship
counts.coral <- predGam %>%
  rownames_to_column("image") %>%
  left_join(t(counts.corr)[ , "Corals", drop=F] %>% 
  as.data.frame() %>%
  rownames_to_column("image") %>%
  mutate(across(-image, ~ ifelse(. > 0 & . < 1, 1, round(.)))), by="image")
counts.demo <- predGam %>%
  rownames_to_column("image") %>%
  left_join(t(counts.corr)[ , "Demosponges", drop=F] %>% 
  as.data.frame() %>%
  rownames_to_column("image") %>%
  mutate(across(-image, ~ ifelse(. > 0 & . < 1, 1, round(.)))), by="image")
counts.glass <- predGam %>%
  rownames_to_column("image") %>% 
  left_join(t(counts.corr)[,"Glass sponges", drop=F] %>% 
  as.data.frame() %>% rownames_to_column("image") %>%
  mutate(across(-image, ~ ifelse(. > 0 & . < 1, 1, round(.)))), by="image") %>% 
  rename(GlassSponges = `Glass sponges`)
counts.ophi <- predGam %>%
  rownames_to_column("image") %>%
  left_join(t(counts.corr)[ , "Ophiuroids", drop=F] %>% 
  as.data.frame() %>%
  rownames_to_column("image") %>%
  mutate(across(-image, ~ ifelse(. > 0 & . < 1, 1, round(.)))), by="image")
counts.pens <- predGam %>%
  rownames_to_column("image") %>%
  left_join(t(counts.corr)[ , "Sea pens", drop=F] %>% 
  as.data.frame() %>%
  rownames_to_column("image") %>%
  mutate(across(-image, ~ ifelse(. > 0 & . < 1, 1, round(.)))), by="image") %>% 
  rename(SeaPens = `Sea pens`)
counts.crinoi <- predGam %>%
  rownames_to_column("image") %>% 
  left_join(t(counts.corr)[ , "Crinoids", drop=F] %>% 
  as.data.frame() %>%
  rownames_to_column("image") %>%
  mutate(across(-image, ~ ifelse(. > 0 & . < 1, 1, round(.)))), by="image")
counts.bryo <- predGam %>%
  rownames_to_column("image") %>%
  left_join(t(counts.corr)[ , "Bryozoans", drop=F] %>% 
  as.data.frame() %>%
  rownames_to_column("image") %>%
  mutate(across(-image, ~ ifelse(. > 0 & . < 1, 1, round(.)))), by="image")

# Run models
gam.coral <- gam(
  Corals ~ slope + depth,
  data = counts.coral,
  family = nb())
gam.demo <- gam(
  Demosponges ~ slope + depth,
  data = counts.demo,
  family = nb())
gam.glass <- gam(
  GlassSponges ~ slope + depth,
  data = counts.glass,
  family = nb())
gam.ophi <- gam(
  Ophiuroids ~ slope + depth,
  data = counts.ophi,
  family = nb())
gam.pens <- gam(
  SeaPens ~ slope + depth,
  data = counts.pens,
  family = nb())
gam.crinoi <- gam(
  Crinoids ~ slope + depth,
  data = counts.crinoi,
  family = nb())
gam.bryo <- gam(
  Bryozoans ~ slope + depth,
  data = counts.bryo,
  family = nb())

####################################################

# Prepare scaling (link to predGam)
scaled <- meta %>%
  dplyr::select(c("slope_25m","depth")) %>%
  rename_with(~ str_remove(.x, "_.*")) %>%
  drop_na() %>%
  as.data.frame() %>%
  scale() 

# Extract scaling parameters
slopeMean <- attr(scaled, "scaled:center")["slope"]
slopeSD   <- attr(scaled, "scaled:scale")["slope"]
depthMean <- attr(scaled, "scaled:center")["depth"]
depthSD   <- attr(scaled, "scaled:scale")["depth"]

# Apply scaling; run predictive models 
# Also depth-responsive taxa (crinoids+bryozoans) were predicted
# Full pipeline showed similar hotspot extents, but weaker ENV links  
# Hence: focus on slope-responsive taxa
# All calculations documented here for reproducibility
bioPredict <- ps118_combined %>% 
  mutate(
    depthReal = abs(depth),
    slope = (ps118_slope - slopeMean) / slopeSD,
    depth = (depthReal - depthMean) / depthSD) %>%
  mutate(
    corals = predict(gam.coral, newdata = ., type="response"),
    demosponges = predict(gam.demo,  newdata = ., type="response"),
    glassSponges = predict(gam.glass, newdata = ., type="response"),
    ophiuroids = predict(gam.ophi, newdata = ., type="response"),
    seaPens = predict(gam.pens, newdata = ., type="response"),
    crinoids = predict(gam.crinoi, newdata = ., type="response"),
    bryozoans = predict(gam.bryo, newdata = ., type="response")) %>%
  mutate(
    total_density = corals + demosponges + seaPens +  
    glassSponges + ophiuroids) %>%
  mutate(
    total_density_all = corals + demosponges +  
    glassSponges + ophiuroids + seaPens +
    crinoids + bryozoans) %>%
  dplyr::rename(
    depth_scaled = depth, slope_scaled = slope)

## Total density: 90 billion
sum(bioPredict$total_density *625 / 1e9)
sum(bioPredict$total_density_all *625 / 1e9)

# Detailed summary
bioPredict %>%
  summarise(
    total = sum(total_density, na.rm=T) *625,
    median_m2 = median(total_density, na.rm=T),
    mean_m2 = mean(total_density, na.rm=T),
    max_m2 = max(total_density, na.rm=T)) %>%
  mutate(across(everything(), ~ format(round(.x, 2), scientific=F, big.mark=","))) %>%
  pivot_longer(everything())

# Deviance explained
data.frame(
  Taxon = c("Coral","Demosponges","Glass sponges","Ophiuroids","Sea pens"),
  Deviance_Percent = c(
    round(summary(gam.coral)$dev.expl *100, 2),
    round(summary(gam.demo)$dev.expl *100, 2),
    round(summary(gam.glass)$dev.expl *100, 2),
    round(summary(gam.ophi)$dev.expl *100, 2),
    round(summary(gam.pens)$dev.expl *100, 2)))

## GEOTIFF EXPORT
# Figure 6b
writeRaster(c(
  rast(bioPredict[, c("x","y","ps118_slope")], type="xyz", crs=crs),
  rast(bioPredict[, c("x","y","depthReal")], type="xyz", crs=crs),
  rast(bioPredict[, c("x","y","total_density")], type="xyz", crs=crs)),
  "~/Rdata/bioPredict_final.tif", filetype="GTiff", overwrite=T)

