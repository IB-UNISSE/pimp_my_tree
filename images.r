## Paquetes
library(tidyverse)
library(ggtree)
library(treeio)
library(ape)
library(ggimage)

# Archivo ML (NEWICK)
f_raxml <- "raxml_cox1_Stenopelmatus.tre"

# Lectura con ape
ml_phylo <- read.tree(f_raxml)

# geom_tiplab() agregra nombres de terminales
# size controla el tamaño del texto
ml_p <- ggtree(ml_phylo) 

ml_df <- ml_p$data

df_stenopelmatus <- read.csv("stenopelmatus.csv") %>%
    rename(label = Sample)  # renombrar las columna Sample por label

# 2) Lista imágenes disponibles en la carpeta
imgs <- list.files("stenopelmatus", pattern = "\\.jpe?g$", full.names = TRUE)

# 3) Crea data.frame con nombres base de archivo
df_imgs <- tibble(
    img   = imgs,
    label = file_path_sans_ext(basename(imgs))
)

# 4) Une las imágenes a tu tabla principal
df_stenopelmatus <- df_stenopelmatus %>%
    left_join(df_imgs, by = "label")

ml_p <- ml_p %<+% df_stenopelmatus

# Rango en X (distancia/tiempo)
# xr → te dice de dónde a dónde llega el árbol en horizontal.
xr <- range(ml_df$x, na.rm = TRUE)

# Rango en Y (posición de tips/nodos)
# yr → te da el número mínimo y máximo de posiciones verticales (básicamente cuántos tips).
yr <- range(ml_df$y, na.rm = TRUE)

# 5% de aire a izquierda/derecha
pad_left  <- 0.05 * diff(xr)
pad_right <- 0.05 * diff(xr)

# obtener el numero de terminales
ntips_s <- ml_df %>%
    filter(isTip == "TRUE") %>%
    nrow()

# Aire extra en X (2% del rango) para no cortar etiquetas
pad_x <- 0.8 * diff(xr)

# Paleta por categoría funcional (ajústala si quieres)
pal <- c(
    "Stenopelmatus_apterous"     = "#56ae6c",
    "Stenopelmatus_micropterous" = "#a24f99",
    "Stenopelmatus_macropterous" = "#af953c",
    "Ammopelmatus_apterous"     = "#6971c9",
    "Outgroup"        = "#ba4a4f"
)

ml_p_adj <- ml_p +
    geom_treescale(y = -3.5, width = 0.02) + # escala sustituciones por sitio.
    scale_x_continuous(limits = c(xr[1] - 0.2, xr[2] + pad_x),
                       expand = c(0, 0)) +   # Limites exactos sin padding automático
    scale_y_continuous(limits = c(-5, ntips_s + 3),
                       expand = c(0, 0)) +
    coord_cartesian(clip = "off") +          # Permitir etiquetas largas fuera del panel
    theme(plot.margin = margin(5.5, 25, 5.5, 5.5)) # Más aire a la derecha

ml_p_adj  <- ml_p_adj  +
    # Negro: >80
    geom_point2(aes(subset = !isTip & as.numeric(label) > 80),
                size = 2.5, shape = 16, color = "black") +
    # Gris: 50–80
    geom_point2(aes(subset = !isTip & as.numeric(label) >= 50 & as.numeric(label) <= 80),
                size = 2.5, shape = 16, color = "grey40") +
    # Blanco: <50
    geom_point2(aes(subset = !isTip & as.numeric(label) < 50),
                size = 2.5, shape = 21, fill = "white", color = "black") + 
    geom_tiplab(
        aes(image = img, subset = !is.na(img)),  # 👈 clave
        geom     = "image",
        size     = 0.04,
        align    = TRUE,
        linetype = "dotted",
        offset   = 0.2
    ) +
    geom_tiplab(
        aes(label = text, subset = !is.na(text) & nzchar(trimws(text)) ),
        geom          = "label",      # 👈 necesario para que 'fill' funcione
        align         = TRUE,
        linetype      = "dotted",
        fill          = "white",  # 👈 ahora sí aplica
        offset        = 0.08,
        size          = 1.8,
        na.rm         = TRUE
    ) +
    geom_tiplab(
        aes(fill = Species, label = label),  # fill por especie
        color = "grey15",
        geom = "label",                      # cajita detrás del texto
        label.size = 0,                      # sin borde en la cajita
        label.padding = unit(0.12, "lines"), # relleno interno de la cajita
        size = 2,
        offset = 0.003,
        show.legend = TRUE
    ) +
    geom_image(x=0.09, y=90, image = ("stenopelmatus/cara_nino_1.png"), size=0.1) +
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

ml_p_adj 
