library(ggplot2)

df <- data.frame(
  tier = c("Taxonomic\nidentifiers",
           "Canonical\nnames",
           "Alias /\nsynonym table",
           "Chinese\nvocabulary"),
  entries = c(7332, 7332, 27837, 17499)
)

df$tier <- factor(df$tier, levels = df$tier)

bar_fill   <- "#D6DFEC"
bar_border <- "black"
bar_width  <- 0.65

p <- ggplot(df, aes(x = tier, y = entries)) +
  geom_col(fill = bar_fill,
           colour = bar_border,
           width = bar_width,
           linewidth = 0.3) +
  scale_y_continuous(limits = c(0, 32000),
                     breaks = seq(0, 30000, 10000),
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

ggsave("virus_tier.pdf", p,
       width = 4.5, height = 3.2, units = "cm",
       device = cairo_pdf)


df <- data.frame(
  group = c("geo",
            "context",
            "host",
            "condition"),
  entries = c(31, 50, 45, 15)
)

df$group <- factor(df$group, levels = df$group)

bar_fill   <- "#C7C7D5"
bar_border <- "black"
bar_width  <- 0.65

p <- ggplot(df, aes(x = group, y = entries)) +
  geom_col(fill = bar_fill,
           colour = bar_border,
           width = bar_width,
           linewidth = 0.3) +
  scale_y_continuous(limits = c(0, 60),
                     breaks = seq(0, 60, 15),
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

ggsave("context_tier.pdf", p,
       width = 4.5, height =  3.2, units = "cm",
       device = cairo_pdf)



###figE,F evaluation of virus name recognition ###
# Fig E： Input data-the number of yes and no before and after virus linking ----
fill_blue   <- "#7FA8C9"
fill_yellow <- "#F0DDAE"

df_ratio <- data.frame(
  group  = factor(rep(c("Before", "After"), each = 2), levels = c("Before", "After")),
  status = factor(rep(c("Correct", "Incorrect"), times = 2), levels = c("Correct", "Incorrect")),
  ratio  = c(196 / 378 * 100, 182 / 378 * 100, 362 / 378 * 100, 16 / 378 * 100)
)

bar_border  <- "black"
bar_width   <- 0.55
dodge_width <- 0.68

p_ratio <- ggplot(df_ratio, aes(x = group, y = ratio, fill = status)) +
  geom_col(colour = bar_border,
           width = bar_width,
           linewidth = 0.3,
           position = position_dodge(width = dodge_width)) +
  scale_fill_manual(values = c(Correct = fill_blue, Incorrect = fill_yellow)) +
  scale_y_continuous(limits = c(0, 110),
                     breaks = seq(0, 100, 25),
                     expand = c(0, 0)) +
  coord_cartesian(clip = "off") + 
  theme_void(base_family = "Helvetica") +
  theme(
    panel.border         = element_rect(colour = "black",
                                        fill = NA,
                                        linewidth = 0.2),
    axis.ticks.y         = element_line(colour = "black", linewidth = 0.2),
    axis.ticks.length.y  = unit(0.04, "cm"),
    plot.margin          = margin(4, 4, 4, 4),
    legend.position      = "right",
    legend.title         = element_blank(),
    legend.text          = element_blank(),
    legend.key.size      = unit(0.3, "cm")
  )

print(p_ratio)

ggsave("hit_ratio.pdf", p_ratio,
       width = 5, height = 3.5, units = "cm",
       device = cairo_pdf)

# FigF： Before-to-After transition matrix (without any text or numbers, to be added manually later)
df_trans <- data.frame(
  before = factor(c("No", "No", "Yes", "Yes"), levels = c("No", "Yes")),
  after  = factor(c("No", "Yes", "No", "Yes"), levels = c("No", "Yes")),
  count  = c(16, 166, 0, 196)
)

p_trans <- ggplot(df_trans, aes(x = before, y = after, fill = count)) +
  geom_tile(colour = "white", linewidth = 1) +
  scale_fill_gradient(low = fill_yellow, high = fill_blue, limits = c(0, 200)) +
  coord_fixed() +
  theme_void(base_family = "Arial") +
  theme(
    legend.position = "right",
    legend.key.height = unit(0.25, "cm"),
    legend.key.width  = unit(0.25, "cm"),
    legend.text = element_text(size = 6),
    legend.title = element_blank(),
    plot.margin     = margin(4, 4, 4, 4)
  )

print(p_trans)

ggsave("hit_transition.pdf", p_trans,
       width = 4.5, height = 4, units = "cm",
       device = cairo_pdf)

