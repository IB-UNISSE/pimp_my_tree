library(dplyr)
library(readr)
library(tidyr)
library(tibble)

csv_path <- "docs/stenopelmatus.csv"

# 1) Leer y asegurar columnas clave
df <- read_csv(csv_path, show_col_types = FALSE) %>%
    rename(label = Sample)

# Usa region_full si no existe Region
if (!"Region" %in% names(df)) {
    if ("region_full" %in% names(df)) {
        df <- df %>% mutate(Region = region_full)
    } else {
        stop("Falta 'Region' (o 'region_full') en el CSV.")
    }
}

# 2) Alas (1/0) + columnas WW/NW con COLOR EN ESPAÑOL; filtra labels a omitir
omit_labels <- c("KY296452", "KY364002", "NC028063")
df <- df %>%
    mutate(
        # deja el color tal cual viene en el CSV
        Color_es = as.character(Color),
        Alas = ifelse(tolower(Presencia_alas) %in% c("si","sí","yes","1","true"), 1, 0),
        WW = ifelse(Alas == 1, Color_es, NA_character_),
        NW = ifelse(Alas == 0, Color_es, NA_character_)
    ) %>%
    filter(!label %in% omit_labels)

# 3) Siglas de región (sin "Mexico:" y stopwords)
mk_initials <- function(reg) {
    if (is.na(reg) || reg == "") return(NA_character_)
    s <- gsub("^Mexico:\\s*", "", reg, ignore.case = TRUE)   # quita prefijo
    s <- gsub("[^A-Za-z ]", " ", s)
    words <- strsplit(s, "\\s+")[[1]]
    words <- words[words != ""]
    drop <- c("province","region","state","of","the","and","del","de","la","el")
    words <- words[!tolower(words) %in% drop]
    if (!length(words)) return(NA_character_)
    paste(toupper(substr(words, 1, 1)), collapse = "")
}

reg_levels <- unique(df$Region)
init_vec <- sapply(reg_levels, mk_initials, USE.NAMES = FALSE)

# Asegura siglas únicas si chocan
make_unique <- function(x) {
    dup <- duplicated(x) | duplicated(x, fromLast = TRUE)
    if (any(dup)) {
        counts <- ave(seq_along(x), x, FUN = seq_along)
        x[dup] <- paste0(x[dup], counts[dup])
    }
    x
}
init_vec <- make_unique(init_vec)
names(init_vec) <- reg_levels

# 4) Ancho por región: cada celda = COLOR EN ESPAÑOL si la muestra pertenece a esa región
wide_regions <- df %>%
    transmute(label, Region, Color_es,
              RegSigla = init_vec[match(Region, names(init_vec))]) %>%
    pivot_wider(
        names_from  = RegSigla,
        values_from = Color_es,
        values_fn   = \(x) dplyr::first(na.omit(x)),  # por si hay duplicados
        values_fill = NA
    )

# 5) Ensamblar matriz final: rownames=label, columnas: WW, NW, regiones
mat_df <- df %>%
    select(label, WW, NW) %>%
    distinct() %>%
    left_join(wide_regions, by = "label") %>%
    arrange(label) %>%
    select(-c("Region", "WW", "NW"))   # por si quedó

mat <- mat_df %>%
    column_to_rownames("label") %>%
    as.matrix()

# 6) (Opcional) guardar
dir.create("out", showWarnings = FALSE)
write.csv(mat_df, "out/matriz_WW_NW_regiones_colorES.csv", row.names = FALSE)
saveRDS(mat, "out/matriz_WW_NW_regiones_colorES.rds")

# vistazo
mat[1:min(10, nrow(mat)), , drop = FALSE]
