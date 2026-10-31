viral <- read_csv("../../CombinedData/combined_result/03.vOTU_Abundance_taxonomy.csv", col_names = T)
meta <- read_csv("../../CombinedData/vOTU_metadata_20261023.csv", col_names = T) %>%
  rename(sample = Run_accession) %>%
  mutate(Sample_type = str_to_sentence(Sample_type))   

virus <- read_csv("../../CombinedData/taxids_list_20260201_removesp_viral.csv", col_names = T)
non_phage <- virus %>% filter(isphage == "FALSE") %>% pull(species_taxid)
phage <- virus %>% filter(isphage == "TRUE") %>% pull(species_taxid)

viral_df <- viral %>%
  left_join(meta, by = "sample") %>%
  filter(str_detect(checkv_quality, "High-quality|Complete")) %>% 
  filter(Group == "Geographic_Environment")


# ============ Panel B: The number of samples and vOTUs for each sample type of environment ============
library(svglite)   

types9 <- as.character(datB$Sample_type)[1:9]

datB9 <- datB %>%
  filter(Sample_type %in% types9) %>%
  mutate(Sample_type = factor(Sample_type, levels = types9))

pal_type9 <- pal_fixed[types9]


scale_fac <- max(datB9$n_samp) / max(datB9$n_votu)
x_max <- ceiling(max(datB9$n_samp) / 100) * 100

pal_fixed <- c(
  "Soil"        = "#E49195",
  "Groundwater" = "#7FCECF",
  "Wastewater"  = "#F5E892",
  "Sediment"    = "#98D3BE",
  "Marine"      = "#D5E5E0",
  "Sewage"      = "#FCDDE2",
  "Water"       = "#CDE1A2",
  "Sludge"      = "#A6CD59",
  "Seawater"    = "#DBC8CF",
  "Plastisphere"= "#ADDCF4",
  "Lake water"  = "#9B9DB9",
  "Farmland"    = "#B3DDCD",
  "Brine"       = "#C09CB5",
  "Wetland"     = "#F99C50",
  "Stream"      = "#7BB0BF",
  "River"       = "#B2CAA0",
  "Pigpen"      = "#F5C68A",
  "Biofilm"     = "#C9C9E2"
)
pal_type <- pal_fixed[names(pal_fixed) %in% as.character(datB$Sample_type)]

pB <- ggplot(datB9, aes(x = n_samp, y = Sample_type)) +
  geom_col(aes(fill = Sample_type), colour = "black",
           width = 0.72, linewidth = 0.1) +
  geom_point(aes(x = n_votu * scale_fac),
             size = 0.8, shape = 18, colour = "black") +
  scale_x_continuous(
    limits = c(0, x_max),
    breaks = seq(0, x_max, x_max / 4),
    expand = c(0, 0),
    sec.axis = sec_axis(~ . / scale_fac, name = "Detected High-quality vOTUs")
  ) +
  scale_fill_manual(values = pal_type9) +
  guides(fill = guide_legend(title = "Sample type", ncol = 1,
                             keyheight = 0.28, keywidth = 0.28,reverse = TRUE, 
                             title.theme = element_text(size = 6, face = "bold",
                                                        colour = "black"),
                             label.theme = element_text(size = 6, colour = "black"))) +
  coord_cartesian(clip = "off") +
  theme_void(base_family = "Helvetica") +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.2),
    panel.background = element_blank(),
    plot.background = element_blank(),
    axis.ticks.x = element_line(colour = "black", linewidth = 0.2),
    axis.ticks.length.x = unit(0.04, "cm"),
    axis.ticks.x.top = element_line(colour = "black", linewidth = 0.2),
    axis.ticks.length.x.top = unit(0.04, "cm"),
    axis.text.y = element_text(size = 7, colour = "black"),
    axis.text.x = element_text(size = 7, colour = "black"),
    axis.text.x.top = element_text(size = 7, colour = "black"),
    axis.title.x = element_text(size = 7, colour = "black", margin = margin(t = 4)),
    axis.title.x.top = element_text(size = 7, colour = "black", margin = margin(b = 4)),
    plot.title = element_text(size = 7, face = "bold", hjust = 0,
                              colour = "black", margin = margin(b = 8)),
    plot.margin = margin(4, 4, 4, 4),
    legend.position = c(0.98, 0.98),
    legend.justification = c(1, 1),
    legend.background = element_rect(fill = alpha("white", 0.6), colour = NA),
    legend.key.size = unit(0.22, "cm"),
    legend.margin = margin(2, 2, 2, 2)
  ) +
  labs(x = "Number of samples", y = NULL,
       title = "Environmental samples and vOTUs")

print(pB)

ggsave("panelB_overview_2.svg", pB, width = 8, height = 6, units = "cm")  


# ============ Panel C: Heatmap of sample types and virus families ============
TOP_N <- 20
types9 <- as.character(datB$Sample_type)[1:9]

fam_order <- viral_df %>%
  filter(!is.na(Sample_type), Sample_type %in% types9) %>%
  count(family, name = "n") %>% arrange(desc(n)) %>%
  slice_head(n = TOP_N) %>% pull(family)


datF <- viral_df %>%
  filter(!is.na(Sample_type), Sample_type %in% types9) %>%
  select(Sample_type, sample, family) %>% distinct() %>%
  count(Sample_type, family, name = "n_det") %>%
  left_join(type_n, by = "Sample_type") %>%
  mutate(pct = 100 * n_det / n_samp) %>%
  mutate(x = as.numeric(factor(family, levels = fam_order)),
         y = as.numeric(factor(Sample_type, levels = types9))) %>%
  tidyr::complete(x = seq_len(TOP_N), y = seq_len(length(types9)),
                  fill = list(pct = 0)) %>%
  mutate(family = fam_order[x],
         Sample_type = factor(types9[y], levels = types9))

pC <- ggplot(datF, aes(x = x, y = y, fill = pct)) +
  geom_tile(linewidth = 0) +
  scale_x_continuous(breaks = seq_len(TOP_N), labels = fam_order,
                     expand = expansion(add = c(0.5, 0.2))) +
  scale_y_continuous(breaks = seq_len(length(types9)), labels = types9,
                     expand = expansion(add = 0.6)) +
  scale_fill_gradientn(colours = c("#F7F7F7","#C6DBEF","#6BAED6","#2171B5","#08306B"),
                       name = "Detected in
samples (%)", limits = c(0, 100)) +
  new_scale_fill() +
  geom_tile(data = data.frame(x = 0.25, y = seq_len(length(types9)),
                              Sample_type = types9),
            aes(x = x, y = y, fill = Sample_type),
            width = 0.28, height = 1, linewidth = 0, inherit.aes = FALSE) +
  scale_fill_manual(values = pal_fixed, guide = "none") +
  coord_cartesian(clip = "off") +
  theme_void(base_family = "Helvetica") +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.2),
        panel.background = element_blank(), plot.background = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 6, colour = "black"),
        axis.text.y = element_text(size = 7, colour = "black"),
        axis.ticks = element_blank(),
        plot.title = element_text(size = 7, face = "bold", hjust = 0,
                                  colour = "black", margin = margin(b = 8)),
        plot.margin = margin(4, 4, 30, 4),
        legend.title = element_text(size = 6, face = "bold", colour = "black"),
        legend.text = element_text(size = 6, colour = "black"),
        legend.key.height = unit(0.35, "cm"), legend.key.width = unit(0.18, "cm"),
        legend.margin = margin(2, 2, 2, 2)) +
  labs(x = NULL, y = NULL, title = "Family detection across sample types")

print(pC)
ggsave("panelC_overview.svg", pC, width = 10, height = 6, units = "cm")


# ============ Panel D: top10 virus species in each sample type ============

sp_col <- "ename"   
TOP_K  <- 10
types9 <- as.character(datB$Sample_type)[1:9]

type_n9 <- datB9 %>%
  transmute(Sample_type = as.character(Sample_type), n_samp)

datD <- viral_df %>%
  filter(Sample_type %in% types9, !is.na(.data[[sp_col]])) %>%
  transmute(Sample_type, sample, species = .data[[sp_col]]) %>%
  distinct() %>%
  count(Sample_type, species, name = "n_det") %>%
  left_join(type_n9, by = "Sample_type") %>%
  mutate(pct = 100 * n_det / n_samp) %>%
  group_by(Sample_type) %>%
  arrange(desc(pct), desc(n_det), species, .by_group = TRUE) %>%
  slice_head(n = TOP_K) %>%
  mutate(rank = row_number()) %>%
  ungroup()

make_ramp <- function(col, n = TOP_K, dark = 0.10, light = 0.20) {
  mix <- function(c1, c2, p) colorRampPalette(c(c1, c2))(101)[round(p * 100) + 1]
  colorRampPalette(c(mix(col, "black", dark),
                     mix(col, "white", light)))(n)
}
ramp_list <- lapply(pal_fixed[types9], make_ramp)

datD <- datD %>%
  mutate(fill_col = mapply(function(t, r) ramp_list[[t]][r],
                           Sample_type, rank, USE.NAMES = FALSE),
         y_id = paste(Sample_type, species, sep = "___")) %>%
  arrange(factor(Sample_type, levels = types9), rank)

datD <- datD %>%
  mutate(y_id = factor(y_id, levels = rev(unique(y_id))),
         Sample_type = factor(Sample_type, levels = types9))

pD <- ggplot(datD, aes(x = pct, y = y_id)) +
  geom_point(aes(size = n_det, fill = fill_col),
             shape = 21, colour = "grey25", stroke = 0.11) +
  scale_fill_identity() +
  scale_size_continuous(range = c(0.6, 2.2), name = "Detected in\nsamples (n)") +
  scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
  scale_x_continuous(breaks = c(0, 50, 100)) +
  facet_wrap(~ Sample_type, ncol = 3, scales = "free_y") +
  coord_cartesian(xlim = c(0, 105), clip = "off") +
  guides(size = guide_legend(
    override.aes = list(fill = "grey60", colour = "grey25"),
    title.theme = element_text(size = 6, face = "bold", colour = "black"),
    label.theme = element_text(size = 6, colour = "black"))) +
  theme_classic(base_family = "Helvetica") +
  theme(
    axis.line          = element_line(colour = "black", linewidth = 0.2),
    axis.ticks         = element_line(colour = "black", linewidth = 0.2),
    axis.ticks.length  = unit(0.04, "cm"),
    axis.text.y        = element_text(size = 5, colour = "black"),
    axis.text.x        = element_text(size = 6, colour = "black"),
    axis.title.x       = element_text(size = 7, colour = "black", margin = margin(t = 4)),
    strip.background   = element_blank(),
    strip.text         = element_text(size = 7, face = "bold", colour = "black"),
    panel.spacing.x    = unit(0.4, "cm"),
    panel.spacing.y    = unit(0.2, "cm"),  
    panel.background   = element_blank(),
    plot.background    = element_blank(),
    plot.title         = element_text(size = 7, face = "bold", hjust = 0,
                                      colour = "black", margin = margin(b = 8)),
    plot.margin        = margin(4, 4, 4, 4),
    legend.position    = "right",
    legend.key.size    = unit(0.25, "cm"),
    legend.margin      = margin(2, 2, 2, 2)
  ) +
  labs(x = "Prevalence (%)", y = NULL,
       title = "Top 10 viral species across different sample types")

print(pD)
ggsave("panelD_top_species.svg", pD, width = 20, height = 10, units = "cm")


#fig5E sample distribution of human associated viruses###
human_sp <- c(
  "Mamastrovirus hominis",
  "Human astrovirus",
  "Bocaparvovirus primate1",
  "Bocaparvovirus primate2",
  "Mastadenovirus faecale",
  "Human feces pecovirus",
  "Burzaovirus intestinihominis"
)

human_virus <- viral_df %>% filter(ename %in% human_sp)

virus_levels <- human_virus %>% count(ename, sort = TRUE) %>% pull(ename)
virus_pool   <- c("#E4572E",
                  "#F3A712",
                  "#29A19C",
                  "#4C78A8",
                  "#A8C256",
                  "#E58BB0",
                  "#8C6A4F",
                  "#6BC5D2",
                  "#F28E6D",
                  "#7A9E7E")
virus_colors <- setNames(virus_pool[seq_along(virus_levels)], virus_levels)

#### fig5f The number of vOTUs for each sample type × virus####

datF2 <- human_virus %>%
  count(Sample_type, ename, name = "n_votu")

tot_type <- datF2 %>%
  group_by(Sample_type) %>%
  summarise(tot = sum(n_votu), .groups = "drop")

type_order <- tot_type %>% arrange(desc(tot)) %>% pull(Sample_type)

datF2 <- datF2 %>%
  mutate(Sample_type = factor(Sample_type, levels = type_order),
         ename       = factor(ename, levels = virus_levels))
tot_type <- tot_type %>% mutate(Sample_type = factor(Sample_type, levels = type_order))

p_bar2 <- ggplot(datF2, aes(x = Sample_type, y = n_votu, fill = ename)) +
  geom_col(position = position_fill(reverse = TRUE),
           width = 0.7, colour = "grey25", linewidth = 0.15,
           alpha = 0.7) +
  scale_fill_manual(values = virus_colors, name = NULL, drop = FALSE) +
  scale_x_discrete(expand = expansion(add = 0.45)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     breaks = seq(0, 1, 0.25),
                     expand = expansion(mult = c(0, 0))) +
  coord_cartesian(clip = "off") +
  guides(fill = guide_legend(ncol = 1, reverse = TRUE,
                             keyheight = 0.28, keywidth = 0.28)) +
  theme_classic(base_family = "Helvetica") +
  theme(
    panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.2),
    axis.line          = element_blank(),
    axis.ticks         = element_line(colour = "black", linewidth = 0.2),
    axis.ticks.length  = unit(0.04, "cm"),
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 6, colour = "black"),
    axis.text.y        = element_text(size = 6, colour = "black"),
    axis.title.y       = element_text(size = 7, colour = "black", margin = margin(r = 4)),
    panel.background   = element_blank(),
    plot.background    = element_blank(),
    plot.title         = element_text(size = 7, face = "bold", hjust = 0,
                                      colour = "black", margin = margin(b = 8)),
    plot.margin        = margin(4, 4, 4, 4),
    legend.box.spacing = unit(0.3, "cm"),
    legend.text        = element_text(size = 6, colour = "black"),
    legend.key.size    = unit(0.22, "cm"),
    legend.margin      = margin(2, 2, 2, 2)
  ) +
  labs(x = NULL, y = "Proportion of detected vOTUs",
       title = "Human-associated viruses within each sample type")

print(p_bar2)
ggsave("panel_human_virus_bar_by_type_legend.svg", p_bar2, width = 6, height = 6, units = "cm")


###figure 5f geographical distribution of astroviruses####
world <- ne_countries(scale = "medium", returnclass = "sf")
sf_use_s2(FALSE)
country_centroids <- world %>%
  st_centroid() %>%
  st_coordinates() %>%
  as_tibble() %>%
  mutate(name = world$name) %>%
  rename(lon = X, lat = Y)


astro_names <- c("Human astrovirus", "Mamastrovirus hominis")

country_col <- "Country"

geo_df <- human_virus %>%
  filter(ename %in% astro_names) %>%
  rename(Country = all_of(country_col)) %>%
  filter(!is.na(Country), Country != "") %>%
  mutate(Country = case_when(
    Country == "USA"      ~ "United States of America",
    Country == "Cameroun" ~ "Cameroon",
    TRUE ~ Country
  )) %>%
  count(ename, Country, name = "n_votu")

geo_points <- geo_df %>%
  left_join(country_centroids, by = c("Country" = "name")) %>%
  filter(!is.na(lon))

jitter_r <- 6
jitter_offsets <- tibble(ename = sort(astro_names)) %>%
  mutate(angle      = seq(0, 2 * pi, length.out = n() + 1)[1:n()],
         jitter_lon = cos(angle) * jitter_r,
         jitter_lat = sin(angle) * jitter_r)

geo_points <- geo_points %>%
  left_join(jitter_offsets, by = "ename") %>%
  mutate(lon_jit = lon + jitter_lon,
         lat_jit = lat + jitter_lat,
         ename   = factor(ename, levels = astro_names))

size_breaks  <- pretty(range(geo_points$n_votu), n = 4)
size_breaks  <- size_breaks[size_breaks > 0]
aspect_ratio <- 0.51


p_map <- ggplot() +
  geom_sf(data = world, fill = "#F8F8F8", colour = "grey55", linewidth = 0.1) +
  geom_point(data = geo_points,
             aes(x = lon_jit, y = lat_jit, fill = ename, size = n_votu),
             shape = 21, colour = "grey25", stroke = 0.15, alpha = 0.7) +
  scale_fill_manual(values = virus_colors[astro_names], name = NULL) +
  scale_size_continuous(range = c(1.5, 5), name = NULL, breaks = size_breaks) +
  guides(
    fill = guide_legend(override.aes = list(size = 3, alpha = 0.9), order = 1),
    size = guide_legend(override.aes = list(fill = "grey60"), order = 2)
  ) +
  coord_sf(crs = "+proj=robin", default_crs = sf::st_crs(4326)) +
  theme_void(base_family = "Helvetica") +
  theme(
    aspect.ratio       = aspect_ratio,
    # legend.position = "none"
    legend.position    = "right",
    legend.key.size    = unit(0.25, "cm"),
    legend.spacing.y   = unit(0, "cm"),
    legend.margin      = margin(0, 0, 0, 0),
    legend.box.spacing = unit(0.15, "cm"),
    legend.title       = element_blank(),
    legend.text        = element_text(size = 6)
  )

print(p_map)
ggsave("panel_human_astrovirus_map_with_legend.svg", p_map,width = 8, height = 4, units = "cm")
