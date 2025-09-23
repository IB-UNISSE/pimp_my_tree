library(treeio)
library(ggtree)
library(tidyverse)
library(deeptime)

# Metadata de las muestras
df_stenopelmatus <- read.csv("docs/stenopelmatus.csv") %>%
    rename(label = Sample)   # renombra Sample → label para que haga match

# Leer el árbol anotado por BEAST
beast_tree <- read.beast("docs/Beast_Stenopelmatinae_cox1.tre")

# Quitar sufijos "_cox1" o "_cox1p" de los tips
beast_tree@phylo$tip.label <- beast_tree@phylo$tip.label %>%
    str_remove("_Cox1p?$") %>%      # quita _Cox1 o _Cox1p
    str_remove("\\.\\d+$")          # quita punto y dígitos al final (.1, .2, etc.)

#Edad de la raíz (en Ma si tu MCC está calibrado)
root_age <- max(beast_tree@data$height, na.rm = TRUE)

# Vincular metadatos al árbol
# Con position_nudge(x = -root_age) el tiempo queda en [-root_age, 0]
beast_p <-  ggtree(beast_tree,  position = position_nudge(x = -root_age)) %<+% df_stenopelmatus
    theme_tree2()

# Transformar en data.frame para explorar
beast_df <- beast_p$data

saveRDS(beast_df, "docs/beast.rds")

class(beast_df)

colnames(beast_df) # nombres de todas las columnas


# 2) Rangos y ntips robustos
beast_df <- beast_p$data
xr <- (range(beast_df$x, na.rm = TRUE)) 
pad_x <- 0.02 * diff(xr)
x_min <- floor(xr[1] - pad_x)
x_max <- ceiling(xr[2] + pad_x)
ntips_s <- beast_df %>% 
    dplyr::filter(isTip) %>% 
    nrow()


# Solo tips: x/y + nombre + edad en Ma
tips_xy <- beast_df %>%
    dplyr::filter(isTip) %>%
    dplyr::transmute(
        node,
        tip = label,
        x, y               # 0=presente a la derecha si inviertes el eje
    ) %>%
    mutate(x = 0)

epochs_df <- deeptime::epochs %>%
    select(min_age, max_age)

epoch_limits <- sort(unique(c(-epochs_df$min_age, -epochs_df$max_age, 0)))

pal <- c(
    "Stenopelmatus_apterous"     = "#56ae6c",
    "Stenopelmatus_micropterous" = "#a24f99",
    "Stenopelmatus_macropterous" = "#af953c",
    "Ammopelmatus_apterous"     = "#6971c9",
    "Outgroup"        = "#ba4a4f"
)

prueba_p <- beast_p +
    geom_vline(xintercept = epoch_limits, linetype = "dashed", color = "grey70") + # líneas de fondo
    scale_x_continuous(breaks = seq(-100, 0, 10), 
                       labels = abs(seq(-100, 0, 10))) +
    scale_y_continuous(expand = c(0.02, 0.02)) +
    coord_geo(xlim = c(-102, 8), ylim = c(-2, ntips_s + 3), dat = list("epochs", "periods", "eras"),
              pos = list("b", "b", "b"),
              neg = TRUE, abbrv = list(TRUE, TRUE, FALSE)) +
    geom_tiplab(
        aes(x = 0, y =y, fill = Species, label = label),  # fill por especie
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





prueba_p 

ggsave(prueba_p, file = "prueba.png", height = 10, width = 12, dpi = 300)


p <- ggtree(beast_tree)

rate_rng <- range(p$data$rate[p$data$rate != 1], na.rm = TRUE)

hpd <- as_tibble(beast_tree) %>% 
    select(node, height, height_0.95_HPD) %>% 
    tidyr::unnest_wider(height_0.95_HPD, names_sep = "_") %>% 
    # a veces hay NAs en tips o nodos sin HPD
    filter(!is.na(height_0.95_HPD_1), !is.na(height))

coords  <- p %>% select(node, y)

# Unir y dibujar barras HPD horizontales
hpddf <- left_join(coords, hpd, by = "node") 

max(hpddf$height_0.95_HPD_1)


p +
    aes(color = rate) +
    scale_color_viridis_c(limits = rate_rng, na.value = "grey80", name = "Tasa") +
    theme(legend.position = "right") +
    geom_segment(
        data = hpddf,
        aes(x = (height_0.95_HPD_1*-1)+root_age, xend = (height_0.95_HPD_2*-1)+root_age, y = y, yend = y),
        linewidth = 2, alpha = 0.3, color = "red") + 
    theme_tree2()


ggtree(beast_tree) +
    geom_tiplab(size = 1.5) +
    geom_text2(aes(label = node, subset = !isTip),
               hjust = -0.1, size = 2.7, color = "gray25") 

nesppp <-p$data

head(nesppp)

file <- system.file("extdata/MEGA7", "mtCDNA_timetree.nex", package = "treeio")
x <- read.mega(file)

p1 <- ggtree(x) + geom_range('reltime_0.95_CI', color='red', size=3, alpha=.3)
p2 <- ggtree(x) + geom_range('reltime_0.95_CI', color='red', size=3, 
                             alpha=.3, center='reltime')  
p3 <- p2 + scale_x_range() + theme_tree2()


ppppppp <- p1$data






if ("package:tidyterra" %in% search()) detach("package:tidyterra", unload = TRUE, character.only = TRUE)
if ("package:terra" %in% search())     detach("package:terra", unload = TRUE, character.only = TRUE)
if ("terra" %in% loadedNamespaces())   unloadNamespace("terra")

options(repos = c(REPO = "https://packagemanager.posit.co/cran/__linux__/jammy/latest"))

# 1) Eliminar instalaciones previas en tus librerías de usuario/site
targets <- c(
    "/home/stoich/R/x86_64-pc-linux-gnu-library/4.5",
    "/usr/local/lib/R/site-library",
    "/usr/lib/R/site-library"         # NO tocamos /usr/lib/R/library (base)
)
for (lib in targets) {
    for (p in c("tidyterra","terra")) {
        d <- file.path(lib, p)
        if (dir.exists(d)) { message("Borrando: ", d); unlink(d, recursive = TRUE, force = TRUE) }
    }
}

# 2) Reinstalar en orden correcto
install.packages("Rcpp")             # Rcpp primero
install.packages("terra")            # debe quedar >= 1.8.10
install.packages("tidyterra")

# 3) Verificar versiones y rutas
library(terra)
library(tidyterra)
packageVersion("terra")
find.package("terra")












library(dplyr)
library(sf)
library(terra)
library(ggplot2)
library(rnaturalearth)

# ---- 0) Datos: df_stenopelmatus con columnas label, Lat, Long, Species ----
# Limpieza: convertir a numérico y descartar NAs / fuera de rango
df <- df_stenopelmatus %>%
    mutate(
        Lat  = suppressWarnings(as.numeric(Lat)),
        Long = suppressWarnings(as.numeric(Long))
    ) %>%
    filter(!is.na(Lat), !is.na(Long),
           Lat  >= -90, Lat  <= 90,
           Long >= -180, Long <= 180)

# Si quieres excluir explícitamente filas con caracteres raros previos:
# df <- df_stenopelmatus |> filter(!grepl("[^0-9.\\-]", Lat), !grepl("[^0-9.\\-]", Long)) |> ... (y sigues igual)

# ---- 1) SpatVector y bbox con margen ----
pts_sv <- terra::vect(df, geom = c("Long","Lat"), crs = "EPSG:4326")

bb <- terra::ext(pts_sv)
pad_x <- (bb$xmax - bb$xmin) * 0.15
pad_y <- (bb$ymax - bb$ymin) * 0.15
bb_pad <- terra::ext(
    bb$xmin - pad_x, bb$xmax + pad_x,
    bb$ymin - pad_y, bb$ymax + pad_y
)

# ---- 2) BBox sf (OJO al orden: xmin, ymin, xmax, ymax) ----
bbox <- sf::st_bbox(
    c(
        xmin = bb_pad$xmin,
        ymin = bb_pad$ymin,
        xmax = bb_pad$xmax,
        ymax = bb_pad$ymax
    ),
    crs = sf::st_crs(4326)
)
bbox_sf <- sf::st_as_sfc(bbox)

# ---- 3) Mundo y recorte con sf ----
world_sf  <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
world_roi <- sf::st_crop(world_sf, bbox)  # puedes pasar bbox o st_bbox(bbox_sf)

# ---- 4) Puntos como sf ----
pts_sf <- sf::st_as_sf(df, coords = c("Long","Lat"), crs = 4326)

# ---- 5) Mapa ----
p_map <- ggplot() +
    geom_sf(data = world_roi, fill = "grey95", color = "grey70", linewidth = 0.2) +
    geom_sf(data = pts_sf, aes(color = Species), size = 2, alpha = 0.9) +
    coord_sf(xlim = c(bbox["xmin"], bbox["xmax"]),
             ylim = c(bbox["ymin"], bbox["ymax"]),
             expand = FALSE) +
    theme_minimal(base_size = 11) +
    theme(
        panel.grid = element_line(color = "grey90", linewidth = 0.2),
        legend.position = "bottom"
    ) +
    scale_color_viridis_d(option = "D", end = 0.9)

print(p_map)











# Paquetes
library(dplyr)
library(sf)
library(ggplot2)
library(rnaturalearth)
library(rnaturalearthdata)

# --- 1) Tu df ya limpio ---
# df <- df_stenopelmatus %>%
#   mutate(
#     Lat  = suppressWarnings(as.numeric(Lat)),
#     Long = suppressWarnings(as.numeric(Long))
#   ) %>%
#   filter(!is.na(Lat), !is.na(Long),
#          Lat  >= -90, Lat  <= 90,
#          Long >= -180, Long <= 180)

# --- 2) Pasar a sf (WGS84) ---
pts_sf <- st_as_sf(df, coords = c("Long", "Lat"), crs = 4326)

# --- 3) Bounding box con margen (15%) ---
xr <- range(st_coordinates(pts_sf)[,1], na.rm = TRUE)
yr <- range(st_coordinates(pts_sf)[,2], na.rm = TRUE)
pad_x <- diff(xr) * 0.15
pad_y <- diff(yr) * 0.15
bbox <- st_bbox(c(
    xmin = xr[1] - pad_x,
    ymin = yr[1] - pad_y,
    xmax = xr[2] + pad_x,
    ymax = yr[2] + pad_y
), crs = st_crs(4326))

# --- 4) Mundo recortado a la región de interés ---
world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
world_roi <- st_crop(world, bbox)

# --- 5) Mapa ---
p_map <- ggplot() +
    geom_sf(data = world_roi, fill = "grey95", color = "grey70", linewidth = 0.2) +
    geom_sf(data = pts_sf, aes(color = Species), size = 2, alpha = 0.9) +
    coord_sf(xlim = c(bbox["xmin"], bbox["xmax"]),
             ylim = c(bbox["ymin"], bbox["ymax"]),
             expand = FALSE) +
    labs(x = NULL, y = NULL, color = "Species") +
    theme_minimal(base_size = 11) +
    theme(
        panel.grid = element_line(color = "grey90", linewidth = 0.2),
        legend.position = "bottom"
    ) +
    scale_color_viridis_d(end = 0.9)

# Ver en pantalla
print(p_map)

# Guardar (opcional)
ggsave("docs/mapa_stenopelmatus.png", p_map, width = 8, height = 6, dpi = 300)







# Metadata de las muestras
df_stenopelmatus <- read.csv("docs/stenopelmatus.csv") %>%
    rename(label = Sample)   # renombra Sample → label para que haga match

# Leer el árbol anotado por BEAST
beast_tree <- read.beast("docs/Beast_Stenopelmatinae_cox1.tre")

# Quitar sufijos "_cox1" o "_cox1p" de los tips
beast_tree@phylo$tip.label <- beast_tree@phylo$tip.label %>%
    str_remove("_Cox1p?$") %>%      # quita _Cox1 o _Cox1p
    str_remove("\\.\\d+$")          # quita punto y dígitos al final (.1, .2, etc.)

# 1) Graficar el árbol BEAST + agregar metadatos por 'label'
beast_p <- ggtree(beast_tree, size = 1.3) %<+% df_stenopelmatus

# Anclar el eje temporal: presente en 0, pasado hacia la izquierda
# revts() re-ubica x para que max(x) = 0 (no cambia Y ni rota el árbol)
beast_p <- revts(beast_p)

# Extraer la tabla interna del plot, contiene coordenadas (-x, y)
beast_df <- beast_p$data

# Inspeccionar los nombres de columnas disponibles para mapear/visualizar
colnames(beast_df)


# obtener el numero de terminales
ntips_s <- beast_df %>%
    filter(isTip == "TRUE") %>%
    nrow()

# Aire extra en X (2% del rango) para no cortar etiquetas
pad_x <- 0.05 * diff(xr)

beast_p_adj <- beast_p +
    scale_x_continuous(limits = c(xr[1] - pad_x, xr[2] + pad_x),
                       expand = c(0, 0)) +   # Limites exactos sin padding automático
    scale_y_continuous(limits = c(-5, ntips_s + 3),
                       expand = c(0, 0)) +
    coord_cartesian(clip = "off") +          # Permitir etiquetas largas fuera del panel
    theme_tree2() +
    theme(plot.margin = margin(5.5, 25, 5.5, 5.5),
          axis.text.x  = element_text(size = 14, face = "bold"))

beast_p_adj

























# ----------------------------------------------------------
# Límites geológicos: epochs (para líneas punteadas y ticks)
# ----------------------------------------------------------
epochs_df <- deeptime::epochs %>%
    select(min_age, max_age)              # columnas con edades límite de cada epoch (Ma)

epoch_limits <- sort(unique(            # límites de epochs en el eje negativo (pasado)
    c(-epochs_df$min_age,                 # -min_age y -max_age porque 0 = presente, pasado = negativo
      -epochs_df$max_age, 
      0)                                 # incluye el presente
))


# ----------------------------------------------------------
# Figura base: líneas de epochs, eje temporal, labels de tips,
#              faja geológica y estilo de leyenda/ejes
# ----------------------------------------------------------
beast_p_start <- beast_p +
    
    # (1) Guías temporales: líneas verticales punteadas en límites de epochs
    geom_vline(xintercept = epoch_limits, linetype = "dashed", color = "grey70") +
    
    # (7) Faja geológica (abajo): epochs, periods y eras
    coord_geo(
        xlim  = c(-120, 8),                 # ventana temporal de la faja (pasado a presente)
        ylim  = c(-2, ntips_s + 3),         # altura del panel (ajustada al # de tips)
        dat   = list("epochs", "periods", "eras"),
        pos   = list("b", "b", "b"),        # coloca los 3 niveles “bottom”
        neg   = TRUE,                       # tiempo negativo hacia el pasado (0 = presente)
        abbrv = list(TRUE, TRUE, FALSE)     # epochs/periods abreviados; eras completas
     ) 


# Extraer información de nodos con edades e intervalos HPD 
hpd <- as_tibble(beast_tree) %>% 
    select(node, height, height_0.95_HPD) %>%  # Nos quedamos con nodo, edad y HPD95
    tidyr::unnest_wider(height_0.95_HPD, names_sep = "_") %>% # Desempaqueta la columna list 'height_0.95_HPD' en dos columnas: _1 (mínimo) y _2 (máximo)
    filter(!is.na(height_0.95_HPD_1), !is.na(height)) # Filtra para quedarnos solo con nodos internos (los tips no tienen HPD)

# Extraer coordenadas Y de cada nodo a partir del objeto gráfico ---------------
coords <- beast_p_adj %>% 
    select(node, y)   # Cada nodo tiene asignada una coordenada 'y' en la gráfica

# Unir coordenadas Y con las edades HPD de cada nodo ---------------------------
hpddf <- left_join(coords, hpd, by = "node")

# Dibujar barras horizontales representando los intervalos HPD -----------------
beast_p_adj +
    geom_segment(
        data = hpddf,
        aes(x = height_0.95_HPD_1 * -1,      # Límite inferior de la barra (invertido a negativo para el eje tiempo)
            xend = height_0.95_HPD_2 * -1,   # Límite superior de la barra
            y    = y, 
            yend = y),       # Mantiene la barra horizontal a la altura del nodo
        linewidth = 4,       # Grosor de la barra
        alpha     = 0.3,     # Transparencia
        color     = "red"    # Color de las barras HPD
    )


max(hpd$height_0.95_HPD_2)



# 1) Define 'x' (tu máximo en Ma)
x <- max(hpd$height_0.95_HPD_2, na.rm = TRUE)   # p.ej. 117.1698

# 2) Redondea hacia arriba al múltiplo que quieras (10, 20, etc.)
ceil_to <- function(x, step = 10) step * ceiling(x / step)

ceil_to(1)   # → 120


ceiling(35 / 20) * 20  
