# ── Paquetes (por si faltan)
library(terra)
library(dplyr)
library(rnaturalearth)

# ── Entradas (ajusta rutas si hace falta)
shp_path  <- "docs/Provinces_CCL/ProvinciasMorrone2017_CCL.shp"  # provincias de México
world_sf  <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
world     <- terra::vect(world_sf)  # países como SpatVector
mex_prov  <- terra::vect(shp_path)

# --- 1) Asegurar CRS ---
if (!terra::same.crs(mex_prov, pts)) mex_prov <- terra::project(mex_prov, "EPSG:4326")
if (!terra::same.crs(world,   pts)) world   <- terra::project(world,   "EPSG:4326")

# --- 2) Elegir columnas de provincia/país de forma robusta ---
mex_df <- terra::as.data.frame(mex_prov)
prov_candidates <- c("PROVINCIA","Provincia","provincia","PROV","NOMBRE","NOM_PROV","NOMBRE_PROV","NAME_1","NAME")
prov_col <- prov_candidates[prov_candidates %in% names(mex_df)][1]
if (is.na(prov_col)) {
    txt_cols <- names(mex_df)[sapply(mex_df, \(v) is.character(v) || is.factor(v))]
    txt_cols <- setdiff(txt_cols, c("ID","id","id.x","id.y","FID","fid"))
    prov_col <- if (length(txt_cols)) txt_cols[1] else names(mex_df)[1]
    message("Columna de provincia no detectada; usando: ", prov_col)
}

world_df <- terra::as.data.frame(world)
world_candidates <- c("admin","name_long","name","NAME","NAME_EN","NAME_LONG")
world_col <- world_candidates[world_candidates %in% names(world_df)][1]
if (is.na(world_col)) {
    txt_cols <- names(world_df)[sapply(world_df, \(v) is.character(v) || is.factor(v))]
    world_col <- if (length(txt_cols)) txt_cols[1] else names(world_df)[1]
    message("Columna de país no detectada; usando: ", world_col)
}

# --- 3) Overlay: extraer atributos SOLO de las columnas elegidas ---
prov_info  <- terra::extract(mex_prov[, prov_col, drop=FALSE], pts)  # devuelve columnas: ID, prov_col
world_info <- terra::extract(world[,   world_col, drop=FALSE], pts)  # devuelve columnas: ID, world_col

# --- 4) Construir tabla de puntos con coordenadas ---
pt_df <- as.data.frame(pts)                                  # atributos originales (label, Species, etc.)
coords <- terra::crds(pts, df=TRUE); names(coords) <- c("Long","Lat")  # x=Long, y=Lat en EPSG:4326
pt_df <- cbind(pt_df, coords)

# --- 5) Ensamblar resultado final ---
res <- pt_df |>
    mutate(
        provincia_raw = prov_info[[prov_col]],
        pais_raw      = world_info[[world_col]],
        en_mexico     = tolower(pais_raw) %in% c("mexico","méxico"),
        provincia     = ifelse(en_mexico, provincia_raw, NA_character_),
        pais_fuera    = ifelse(en_mexico, NA_character_, pais_raw),
        pertenece     = ifelse(en_mexico & !is.na(provincia),
                               paste0("México: ", provincia),
                               ifelse(is.na(pais_raw), "Sin país", pais_raw))
    ) 

res <- res %>%
    mutate(
        Region = dplyr::case_when(
            !is.na(provincia) ~ paste0("Mexico: ", provincia),  # <-- sin acento
            !is.na(pais_fuera) ~ pais_fuera,
            !is.na(pais_raw) ~ pais_raw,
            TRUE ~ "Sin país"
        )
    )

 



library(dplyr)
library(readr)

csv_path <- "docs/stenopelmatus.csv" 

# 1) Lee el CSV original (con la columna 'Sample')
df_csv <- read_csv(csv_path, show_col_types = FALSE) %>%
    select(-Region)


# 2) De 'res' toma solo la llave y la columna a pegar
#    (no renombra 'Sample'; usamos la llave cruzada Sample = label)
res_join <- res %>%
    distinct(label, Region)

# 3) Une y deja 'Sample' tal cual
df_out <- df_csv %>%
    left_join(res_join, by = c("Sample" = "label"))
# Si quieres colocar 'region_full' después de 'Species':
# %>% relocate(region_full, .after = Species)

# 4) Guarda (con respaldo del original)
write_csv(df_out, file = "docs/stenopelmatus.csv")
