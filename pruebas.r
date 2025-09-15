library(ggtree)
library(treeio)
library(ape)
library(phytools)
library(tidyverse)

################ cargar el arbol #####################################
stenopelmatus.raxml <- read.newick("docs/raxml_cox1_Stenopelmatus.tre")

################## que tipo de objeto trabajamos ####################
################## y estructura del objeto ##########################
str(stenopelmatus.raxml)

################### graficar con plot base y ggtree ################
plot(stenopelmatus.raxml)

################## diferentes tipos de graficos que se pueden hacer ###########
ggtree(stenopelmatus.raxml)
ggtree(stenopelmatus.raxml, layout="slanted") 
ggtree(stenopelmatus.raxml, layout="circular")
ggtree(stenopelmatus.raxml, layout="fan", open.angle=120)
ggtree(stenopelmatus.raxml, layout="equal_angle")
ggtree(stenopelmatus.raxml, layout="daylight")
ggtree(stenopelmatus.raxml, branch.length='none')
ggtree(stenopelmatus.raxml, branch.length='none', layout='circular')
ggtree(stenopelmatus.raxml, layout="daylight", branch.length = 'none')


############## agregrar nombres de terminales ####### 
#### explicar el data 
ggtree(stenopelmatus.raxml) + 
    geom_tiplab(size = 1.7)
    
############## ver numero de nodo y tip ####### 
ggtree(stenopelmatus.raxml) + 
geom_text2(aes(label = node, subset = !isTip & label != ""),   # data.frame interno (el que ves con ggtree(...)$data)
               hjust = -0.1, size = 2.8)
    
########## rotar arbol ####################    
p_rotate_116 <- ggtree(stenopelmatus.raxml) +
        rotate(node = 116) 

p_rotate_116[[1]]
p_rotate_116[[2]]
    
roted_116 <- p_rotate_116[[2]]$data   

##########################################################
######### tamano de nuestro grafico x y y ################

library(ggtree)
library(ggplot2)

tr <- stenopelmatus.raxml

# Plot base
p <- ggtree(tr) + theme_tree2() + geom_tiplab(size = 2.5)

# Rangos actuales
xr <- range(p$data$x, na.rm = TRUE)
yr <- range(p$data$y, na.rm = TRUE)

# Padding: deja ~5% de espacio a la izquierda y derecha
pad_left  <- 0.05 * diff(xr)
pad_right <- 0.05 * diff(xr)

p +
    # EJE X visible y con margen a la izquierda/derecha
    scale_x_continuous(
        name   = "Distancia (sust./sitio)",        # cambia la unidad si es tiempo
        breaks = pretty(xr, n = 6),
        limits = c(xr[1] - pad_left, xr[2] + pad_right),
        expand = c(0, 0)                            # usamos limits, no expand
    ) +
    # EJE Y visible (índice de taxa) con algunos ticks
    scale_y_continuous(
        name   = "Numero de taxa",
        breaks = pretty(yr, n = 5),
        expand = expansion(mult = c(0.02, 0.04))
    ) +
    # Asegura que se dibujen líneas y ticks de los ejes (ggtree suele ocultarlos)
    theme(
        axis.line.y  = element_line(),
        axis.ticks.y = element_line(),
        axis.text.y  = element_text(size = 8),
        axis.title.y = element_text(size = 10),
        
        axis.line.x  = element_line(),
        axis.ticks.x = element_line(),
        axis.text.x  = element_text(size = 8),
        axis.title.x = element_text(size = 10)
    ) 

##################################################

################# obtener la duistnacia maxima del arbol en x y y #####
xmax <- max(nodeHeights(stenopelmatus.raxml))

ntips <- Ntip(stenopelmatus.raxml)

df_tree <- ggtree(stenopelmatus.raxml)$data

max(df_tree$x)

ntips_s <- df_tree %>%
    filter(isTip == "TRUE") %>%
    nrow()


p <- ggtree(stenopelmatus.raxml)

df_p <- p

####### agregar escala #####
ggtree(stenopelmatus.raxml) +
    geom_tiplab(size = 2.5) +
    geom_treescale(x = 0, y = 0, width = 0.02) 

#### ajustar los limites y

ggtree(stenopelmatus.raxml) +
    geom_tiplab(size = 2.5) +
    geom_treescale(y = -5, width = 0.02) +
    expand_limits(y = c(-10, ntips + 3), x = c(-0.02, xmax)) 

#################### ajustar limites exactos ###############
tr <- stenopelmatus.raxml

# Rango real que usa ggtree
p0 <- ggtree(tr)
xr <- range(p0$data$x, na.rm = TRUE)
yr <- range(p0$data$y, na.rm = TRUE)

pad_x <- 0.02 * diff(xr)          # un pelín de aire a la derecha (opcional)

p <- ggtree(tr) +
    geom_tiplab(size = 2) +
    geom_treescale(y = -5, width = 0.02) +
    # Límites EXACTOS + sin padding automático
    scale_x_continuous(limits = c(xr[1], xr[2] + pad_x),
                       expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(limits = c(-8, ntips + 3),  # o usa Ntip(tr) en vez de 97
                       expand = expansion(mult = c(0, 0))) +
    coord_cartesian(clip = "off") +
    theme(plot.margin = margin(5.5, 25, 5.5, 5.5))  # margen derecho por si hay etiquetas



########################## Guardar graficos ####################



ggsave(p, file="prueba.png", width = 8, height = 10, dpi = 300)

############## manera de visualizar como qudaria el arbol ###############
# sirve al momento de guardar el arbol con ggsave para que no se desconfigure nuestro arbol
#####################
## windows
windows(width = 8, height = 10)   # abre una ventana 8×5 in
print(p)     

quartz(width = 8, height = 10)
print(p)

x11(width = 8, height = 10)
print(p)

W <- 8; H <- 10; DPI <- 300
preview_plot(p, width = W, height = H, dpi = DPI)  

### agregar soporte de los nodos 

ggtree(stenopelmatus.raxml) +
    geom_tiplab(size = 2.5) +
    geom_treescale(x = 0, y = 0, width = 0.02) +
    expand_limits(y = c(-10, ntips + 3), x = c(-0.02, xmax)) +
    geom_text2(aes(label = label, subset = !isTip & label != ""),   # data.frame interno (el que ves con ggtree(...)$data).
                hjust = -0.1, size = 2.8) 



stenopelmatus.nexus <- read.nexus("docs/Beast_Stenopelmatinae_cox1.tre")

str(stenopelmatus.nexus)

plot(stenopelmatus.nexus)

stenopelmatus.beast <- read.beast("docs/Beast_Stenopelmatinae_cox1.tre")

str(stenopelmatus.beast)

stenopelmatus.tree@data$n

ggtree(stenopelmatus.beast)

# Calcular el máximo valor del eje x rama inicio rama final
xmax <- max(nodeHeights(stenopelmatus.beast@phylo))

ntips <- Ntip(stenopelmatus.beast@phylo)   # número de tips

# 3. Graficar y dar espacio extra (20% más)
ggtree(stenopelmatus.beast, size = 0.8) + # grosor de ramas en mm
    geom_tiplab(size = 2.5) +          # texto tips en mm (geom_text usa mm)
    xpand_limits(x = y = ntips + 2)
    xlim(0, xmax * 1.1) +
    ylim(0, ntips + 2)    # agrega 2 unidades de espacio arriba

   
    p$data |>
        dplyr::filter(!isTip, label != "") |>
        dplyr::select(node, label) |>
        head()
    
x11(width = 8, height = 5)
print(p)


"#b7b1b8"
"#6f6a76"
"#352f43"
"#462a41"
"#7e382b"
"#99472e"
"#b56c3f"
"#d6bb63"
