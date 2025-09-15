install.packages(c("ragg", "htmltools", "knitr")) 

preview_png <- function(p, width=8, height=5, dpi=300, bg="white") {
    tf <- tempfile(fileext = ".png")
    ragg::agg_png(filename = tf, width = width, height = height,
                  units = "in", res = dpi, background = bg)
    print(p)
    dev.off()
    # Muestra en el Viewer (RStudio Server) sin depender de rutas del server
    uri <- knitr::image_uri(tf)
    htmltools::html_print(htmltools::tags$img(src = uri, style = "max-width:100%;"))
    invisible(tf)
}


W <- 20; H <- 15; DPI <- 300
p <- ggtree(stenopelmatus.raxml) + theme_tree2() + geom_tiplab(size=2.5)
preview_png(p, width=W, height=H, dpi=DPI)   # ve cómo quedará “de verdad”
# cuando te guste:
ggsave("arbol_300dpi.png", plot=p, width=W, height=H, units="in", dpi=DPI,
       bg="white", device = ragg::agg_png)
ggsave("arbol.pdf", plot=p, width=W, height=H, units="in")  # vector


ggsave(file = "docs/arbol.png", plot = ml_p_adj, width = 8, height = 6, dpi = 300)


# pal: tu paleta por especie (ya definida antes)
fin_p <- ml_p_adj +
    geom_tiplab(
        aes(fill = Species, label = label),  # fill por especie
        color = "grey15",
        geom = "label",                      # cajita detrás del texto
        label.size = 0,                      # sin borde en la cajita
        label.padding = unit(0.12, "lines"), # relleno interno de la cajita
        size = 2.6,
        offset = 0.003,
        show.legend = TRUE
    ) +
    scale_fill_manual(
        values = pal,
        na.value = "black",
        # orden explícito de los grupos
        breaks = c("Ammopelmatus_apterous",
                   "Stenopelmatus_apterous", 
                   "Stenopelmatus_macropterous",
                   "Stenopelmatus_micropterous",
                   "Outgroup"),
        labels = c(Ammopelmatus_apterous = expression(bolditalic("A. apterous")),
                   Stenopelmatus_apterous = expression(bolditalic("S. apterous")),
                   Stenopelmatus_macropterous = expression(bolditalic("S. macropterous")),
                   Stenopelmatus_micropterous = expression(bolditalic("S. micropterous")),
                   Outgroup = expression(bold("Outgroup")))) +
    guides(fill = guide_legend(
        title = "Species",
        # símbolo cuadrado, sin letra y un poco más pequeño para que el gap sea menor
        override.aes = list(shape = 15, size = 4, label = NULL, colour = NA, stroke = 0),
        label.hjust = 0, title.hjust = 0)) +
    theme(
        legend.position      = c(0.02, 0.98),
        legend.justification = c("left", "top"),
        legend.background    = element_rect(fill = "white", color = "white"),
        # menos espacio entre key y texto
        legend.title         = element_text(size = 10, face = "bold"),
        legend.text          = element_text(size = 9, margin = margin(l = 0))
    )

fin_p


milimetros <- 85
pulgadas <- milimetros / 25.4
pulgadas
