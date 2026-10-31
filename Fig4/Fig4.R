##Fig4,绘制啮齿类动物的病毒检出情况####

# ##Fig4b，rodent viruses
## 1. import data
viral <- read_csv("../../CombinedData/combined_result/03.vOTU_Abundance_taxonomy.csv", col_names = T)
meta <- read_csv("../../CombinedData/vOTU_metadata_20261023.csv", col_names = T) %>%
  rename(sample = Run_accession)

virus <- read_csv("../../CombinedData/taxids_list_20260201_removesp_viral.csv", col_names = T)
non_phage <- virus %>% filter(isphage == "FALSE") %>% pull(species_taxid)

viral_df <- viral %>%
  left_join(meta, by = "sample")

viral_nonphage <- viral_df %>%
  filter(taxa %in% non_phage) %>%
  filter(str_detect(checkv_quality, "High-quality|Complete")) %>%
  filter(Group == "Animal")

## ============================================================
## 2. Keep Rodent Host
## ============================================================
host_classify_key <- function(host) {
  case_when(
    grepl("^Rattus|^Mus|^Apodemus|^Niviventer|^Berylmys|^Leopoldamys|^Rhizomys|^Mastomys|^Lophuromys|^Marmota|marmot|^Allocricetulus|^Eothenomys|^Erinaceus|Mouse", host, ignore.case = TRUE) ~ "Rodent",
    TRUE ~ NA_character_
  )
}

viral_labeled <- viral_nonphage %>%
  mutate(host_group = host_classify_key(Host)) %>%
  filter(!is.na(host_group))

viral_labeled %>%
  distinct(host_group, Host) %>%
  arrange(host_group, Host) %>%
  print(n = Inf)

## ============================================================
## 3. Count the number of samples in which each virus occurs among rodent hosts.
## ============================================================
count <- viral_labeled %>%
  count(host_group, ename, name = "n_samples") %>%
  arrange(host_group, desc(n_samples))

count_top <- count %>%
  filter(host_group == "Rodent") %>%
  slice_max(n_samples, n = 35) %>%
  arrange(desc(n_samples)) %>%
  mutate(ename = fct_inorder(ename))

write_csv(count_top, "count_top_rodent_virus.csv")

## ============================================================
## 4. Fig4b
## ============================================================
library(scales)

bar_fill   <- "#B7BFCC"
bar_width  <- 0.8

col_kobu <- "#4A6FA5"     # Kobuvirus aichi
col_roca <- "#C49A55"     # Rocahepevirus ratti

count_top <- count_top %>%
  mutate(hl = case_when(
    ename == "Kobuvirus aichi"     ~ "kobu",
    ename == "Rocahepevirus ratti" ~ "roca",
    TRUE                           ~ "other"
  ))

p <- ggplot(count_top, aes(x = ename, y = n_samples, fill = hl)) +
  geom_col(colour = "black",
           width = bar_width,
           linewidth = 0.3) +
  scale_fill_manual(
    values = c(kobu = col_kobu, roca = col_roca, other = bar_fill),
    guide  = "none"
  ) +
  scale_y_continuous(limits = c(0, max(count_top$n_samples) + 1),
                     expand = c(0, 0)) +
  theme_void(base_family = "Helvetica") +
  theme(
    panel.border        = element_rect(colour = "black",
                                       fill = NA,
                                       linewidth = 0.4),
    axis.ticks.y        = element_line(colour = "black",
                                       linewidth = 0.2),
    axis.ticks.length.y = unit(0.1, "cm"),
    plot.margin         = margin(4, 4, 4, 4)
  )

p

ggsave("fig4b.pdf", p,
       width = 16, height = 5, units = "cm",
       device = cairo_pdf)

##Fig4d，Aichi Virus Detection

kobuvirus_aichi <- viral_df %>%
  filter(taxa %in% non_phage) %>%
  filter(str_detect(checkv_quality, "High-quality|Complete")) %>%
  filter(Group == "Animal" | Group == "Human_Clinical_Application") %>%
  filter(ename == "Kobuvirus aichi")

kobuvirus_host_count <- kobuvirus_aichi %>%
  group_by(Host) %>%
  summarise(n_samples = n_distinct(sample), .groups = "drop")

kobuvirus_host_count_clean <- kobuvirus_host_count %>%
  mutate(Host = str_replace_all(Host, "_", " ")) %>%
  group_by(Host) %>%
  summarise(n_samples = sum(n_samples), .groups = "drop") %>%
  arrange(desc(n_samples))

host_group_classify <- function(host) {
  case_when(
    grepl("Canine|dog", host, ignore.case = TRUE) ~ "Carnivore",
    grepl("Myocastor|Rattus|Rhizomys", host, ignore.case = TRUE) ~ "Rodent",
    grepl("Eidolon", host, ignore.case = TRUE) ~ "Bat",
    grepl("Homo sapiens", host, ignore.case = TRUE) ~ "Human",
    TRUE ~ "Other"
  )
}

df_plot <- kobuvirus_host_count_clean %>%
  mutate(host_group = host_group_classify(Host)) %>%
  arrange(host_group, desc(n_samples)) %>%
  mutate(Host = fct_inorder(Host))

group_summary <- tibble::tribble(
  ~Host,   ~n_samples,
  "Rodent", 6,
  "Dog",    2,
  "Human",  1,
  "Bat",    1
) %>%
  arrange(desc(n_samples)) %>%
  mutate(Host = fct_inorder(Host))


bar_border <- "black"
bar_width  <- 0.7
bar_fill   <- "#4A6FA5" 
p <- ggplot(group_summary, aes(x = Host, y = n_samples)) +
  geom_col(fill = bar_fill,
           colour = bar_border,
           width = bar_width,
           linewidth = 0.3) +
  scale_y_continuous(limits = c(0, max(group_summary$n_samples) + 2),
                     breaks = seq(0, max(group_summary$n_samples) + 2, 2),
                     expand = c(0, 0)) +
  coord_cartesian(clip = "off") + 
  theme_void(base_family = "Helvetica") +
  theme(
    panel.border        = element_rect(colour = "black",
                                       fill = NA,
                                       linewidth = 0.2),
    axis.ticks.y        = element_line(colour = "black",
                                       linewidth = 0.2),
    axis.ticks.length.y = unit(0.04, "cm"),
    legend.position      = "none",
    plot.margin         = margin(4, 4, 4, 4)
  )
print(p)

ggsave("fig4d.pdf", p,
       width = 4.5, height = 4.5, units = "cm",
       device = cairo_pdf)



##Fig4e，rocahepevirus
rocahepevirus_ratti <- viral_nonphage %>%
  filter(ename == "Rocahepevirus ratti")

rocahepevirus_host_count <- rocahepevirus_ratti %>%
  mutate(Host = str_replace_all(Host, "_", " ")) %>%
  count(Host, name = "n_samples") %>%
  arrange(desc(n_samples))

write_csv(rocahepevirus_host_count, "rocahepevirus_ratti_host_count.csv")

df <- rocahepevirus_host_count %>%
  mutate(Host = if_else(
    Host == "Apodemus agrarius Mus musculus Niviventer confucianus Rattus norvegicus Rattus tanezumi Sorex araneus Linnaeus",
    "Mix", Host
  )) %>%
  arrange(desc(n_samples)) %>%
  mutate(Host = fct_inorder(Host))

bar_fill   <- "#C49A55"
bar_border <- "black"
bar_width  <- 0.7

p <- ggplot(df, aes(x = Host, y = n_samples)) +
  geom_col(fill = bar_fill,
           colour = bar_border,
           width = bar_width,
           linewidth = 0.3) +
  scale_y_continuous(limits = c(0, max(df$n_samples) + 2),
                     breaks = seq(0, max(df$n_samples) + 2, 2),
                     expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void(base_family = "Helvetica") +
  theme(
    panel.border        = element_rect(colour = "black",
                                       fill = NA,
                                       linewidth = 0.2),
    axis.ticks.y        = element_line(colour = "black",
                                       linewidth = 0.2),
    axis.ticks.length.y = unit(0.04, "cm"),
    plot.margin         = margin(4, 4, 4, 4)
  )


print(p)

ggsave("fig4e.pdf", p,
       width = 4.5, height = 4.5, units = "cm",
       device = cairo_pdf)
