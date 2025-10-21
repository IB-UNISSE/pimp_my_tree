# ── Paquetes
library(terra)
library(ggplot2)
library(tidyterra)
library(dplyr)
library(readr)
library(ape)
library(ggtree)
library(rnaturalearth)

# ── Archivos
tre_file <- "docs/raxml_cox1_Stenopelmatus.tre"
csv_file <- "docs/stenopelmatus.csv"
shp_path <- "docs/Provinces_CCL/ProvinciasMorrone2017_CCL.shp"   # <= AJUSTA ESTA RUTA

# ── Árbol + datos
ml_phylo <- read.tree(tre_file)

df <- read_csv(csv_file) |>
    rename(label = Sample)

tips <- ml_phylo$tip.label
df_map <- df |>
    filter(label %in% tips, !is.na(Long), !is.na(Lat)) |>
    mutate(
        Color_norm = tolower(trimws(Color)),
        Color_norm = chartr("áéíóúü", "aeiouu", Color_norm),
        Presencia_alas = as.factor(Presencia_alas)
    )

# Diccionario ES->EN y respeto de HEX
dicc <- c(
    "negro"="black","rojo"="red","naranja"="orange","amarillo"="yellow",
    "azul"="blue","verde"="green","morado"="purple","violeta"="purple",
    "rosa"="pink","gris"="grey40","cafe"="saddlebrown","marron"="saddlebrown",
    "blanco"="white","dorado"="gold","plateado"="grey70","cyan"="cyan",
    "turquesa"="turquoise","magenta"="magenta","lila"="orchid"
)
is_hex <- grepl("^#([A-Fa-f0-9]{6}|[A-Fa-f0-9]{3})$", df_map$Color_norm)
df_map$Color_en <- df_map$Color_norm
df_map$Color_en[!is_hex] <- dicc[df_map$Color_norm[!is_hex]]
df_map$Color_en[is.na(df_map$Color_en)] <- NA_character_

pal_tab <- df_map |>
    group_by(Species) |>
    summarise(Color_final = dplyr::first(na.omit(Color_en)), .groups = "drop")

if (anyNA(pal_tab$Color_final)) {
    faltan <- which(is.na(pal_tab$Color_final))
    pal_tab$Color_final[faltan] <- grDevices::hcl.colors(length(faltan), "Okabe-Ito")
}
pal_vals <- setNames(pal_tab$Color_final, pal_tab$Species)
species_breaks <- sort(unique(df_map$Species))

# ── A objetos 'terra'
pts <- terra::vect(df_map, geom = c("Long","Lat"), crs = "EPSG:4326")

# Fondo mundial (rápido)
world_sf <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
world     <- terra::vect(world_sf)

# ── Provincias (shapefile Morrone)
mex_prov <- terra::vect(shp_path)          # lee .shp (usa los .dbf/.shx/.prj de al lado)
if (!terra::same.crs(mex_prov, pts)) {
    mex_prov <- terra::project(mex_prov, "EPSG:4326")
}

# Extensión que cubra provincias + puntos (con padding)
e_pts <- terra::ext(pts)
e_mx  <- terra::ext(mex_prov)
pad   <- 1.5
xlim  <- c(min(e_pts[1], e_mx[1]) - pad, max(e_pts[2], e_mx[2]) + pad)
ylim  <- c(min(e_pts[3], e_mx[3]) - pad, max(e_pts[4], e_mx[4]) + pad)

# ── Mapa: mundo -> provincias -> puntos (capas)
p_map <- ggplot() +
    geom_spatvector(data = world, fill = "grey97", color = "grey70", linewidth = 0.2) +
    geom_spatvector(data = mex_prov, fill = NA, color = "grey20", linewidth = 0.4) +
    geom_spatvector(
        data = pts,
        aes(color = Species, shape = Presencia_alas),
        size = 2.8, alpha = 0.95
    ) +
    scale_color_manual(values = pal_vals, breaks = species_breaks, name = "Especie") +
    guides(shape = guide_legend(title = "Alas")) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank())

p_map

# ── Árbol con misma paleta
ml_p <- ggtree(ml_phylo) %<+% df_map +
    geom_tiplab(aes(color = Species), size = 3, fontface = "italic") +
    scale_color_manual(values = pal_vals, breaks = species_breaks, name = "Especie") +
    theme(legend.position = "right")

ml_p

















# -----------------------------
# 3.1) Construir variable Region
#     - usa region_full del CSV si existe
#     - de lo contrario, la calcula con overlay (provincias/paises)
# -----------------------------
if ("region_full" %in% names(df_map)) {
    df_map <- df_map %>% mutate(Region = factor(region_full))
} else {
    # Overlay para obtener provincia y país
    # Detecta columnas de texto plausibles
    mex_df <- terra::as.data.frame(mex_prov)
    prov_col <- setdiff(names(mex_df)[sapply(mex_df, \(v) is.character(v) || is.factor(v))],
                        c("ID","id","id.x","id.y","FID","fid"))[1]
    if (is.na(prov_col)) prov_col <- names(mex_df)[1]
    
    world_df <- terra::as.data.frame(world)
    world_col <- intersect(c("admin","name_long","name","NAME","NAME_EN","NAME_LONG"), names(world_df))[1]
    if (is.na(world_col)) {
        world_col <- names(world_df)[sapply(world_df, \(v) is.character(v) || is.factor(v))][1]
        if (is.na(world_col)) world_col <- names(world_df)[1]
    }
    
    prov_info  <- terra::extract(mex_prov[, prov_col, drop=FALSE], pts)
    world_info <- terra::extract(world[,   world_col, drop=FALSE], pts)
    
    # Construye region_full (sin acento: "Mexico: <provincia>" o "<pais>")
    pais_vec <- world_info[[world_col]]
    es_mex   <- tolower(pais_vec) %in% c("mexico","méxico")
    reg_full <- ifelse(es_mex, paste0("Mexico: ", prov_info[[prov_col]]), pais_vec)
    reg_full[is.na(reg_full)] <- "Sin país"
    
    # Añade a df_map
    df_map$region_full <- reg_full
    df_map$Region      <- factor(df_map$region_full)
}

# -----------------------------
# 3.2) Paletas para 12 regiones
# -----------------------------
reg_lvls   <- levels(df_map$Region)
n_reg      <- length(reg_lvls)

# 12 shapes legibles (se recortan/reciclan si n_reg != 12)
base_shapes <- c(16,17,15,18,3,4,8,1,2,0,5,6,7,9,10,11,12,13,14,24,25,21,22,23)
shape_vals  <- setNames(base_shapes[seq_len(n_reg)], reg_lvls)

# Colores (paleta continua segura; ajusta si quieres otra)
col_vals <- setNames(grDevices::hcl.colors(n_reg, "Spectral"), reg_lvls)

# Si quieres persistir Region en 'pts' para usarlo directo en el mapa:
pts$Region <- df_map$Region

# -----------------------------
# 3.3) Mapa por Región (color + shape)
# -----------------------------
p_map <- ggplot() +
    geom_spatvector(data = world,   fill = "grey97", color = "grey70", linewidth = 0.2) +
    geom_spatvector(data = mex_prov, fill = NA,      color = "grey20", linewidth = 0.4) +
    geom_spatvector(
        data = pts,
        aes(color = Region, shape = Region),
        size = 2.8, alpha = 0.95
    ) +
    scale_color_manual(values = col_vals,  drop = FALSE, name = "Región") +
    scale_shape_manual(values = shape_vals, drop = FALSE, name = "Región") +
    guides(
        colour = guide_legend(override.aes = list(size = 3)),
        shape  = guide_legend(ncol = 2)
    ) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank())

p_map

