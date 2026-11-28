#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(igraph)
})

# Argumentos
option_list <- list(
  make_option(c("-i", "--input"), type = "character", default = NULL,
              help = "Ruta al archivo TSV de la red (aristas: from, to, weight)"),
  make_option(c("-m", "--modo"), type = "character", default = "completo",
              help = "Modo de ejecución: 'rapido' o 'completo'"),
  make_option(c("-n", "--n_perm"), type = "integer", default = 1000,
              help = "Número de permutaciones para modelos nulos [defecto: 1000]"),
  make_option(c("-s", "--semilla"), type = "integer", default = 123,
              help = "Semilla aleatoria para reproducibilidad [defecto: 123]"),
  make_option(c("-o", "--output"), type = "character", default = "../results/topology",
              help = "Carpeta de salida"),
  make_option(c("-g", "--genes"), type = "character", default = NULL,
              help = "Mapeo de semillas del paso 02: mapeo_genes.csv"),
  make_option(c("-r", "--referencia"), type = "character", default = NULL,
            help = "Red completa de STRING del paso 02b: string_completo.rds"),
make_option(c("-u", "--umbral"), type = "integer", default = NULL,
            help = "Umbral de confianza de STRING (400 a 800)")
)

opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$input)) {
  stop("Error: Debe especificar un archivo de entrada con -i o --input")
}
if (!is.null(opt$genes)) {
  if (is.null(opt$referencia) || is.null(opt$umbral)) {
    stop("Con -g debes indicar también -r y -u.")
  }
  if (!(opt$umbral %in% c(400, 500, 600, 700, 800))) {
    stop("El umbral debe estar entre 400 y 800.")
  }
  if (opt$modo != "completo" || is.na(opt$n_perm) || opt$n_perm < 1) {
    stop("La prueba necesita modo completo y al menos una simulación.")
  }
}

set.seed(opt$semilla) # Establece la semilla para sample_gnm y rewire
dir.create(opt$output, recursive = TRUE, showWarnings = FALSE) # Directorio de salida

# 2. Cargar red e instanciar grafo igraph
edges_df <- read.csv2(opt$input,stringsAsFactors = FALSE)
g <- igraph::graph_from_data_frame(edges_df, directed = FALSE)
g <- igraph::simplify(g, remove.loops = TRUE, remove.multiple = TRUE)
cat("Red cargada:", vcount(g), "nodos y", ecount(g), "aristas\n")

# 3. Métricas Globales (Ambos modos)
# El modo rapido calcula sólo las métricas globales
# el modo ocmpleto calcula añade métricas por nodo, distribucion, modelos nulos y robustez
comp_info <- igraph::components(g)
max_comp_size <- max(comp_info$csize)

metricas_globales <- data.frame(
  nodos = igraph::gorder(g),
  aristas = igraph::gsize(g),
  densidad = igraph::edge_density(g),
  grado_medio = mean(igraph::degree(g)),
  num_componentes = comp_info$no,
  tam_componente_mayor = max_comp_size,
  prop_componente_mayor = max_comp_size / igraph::gorder(g),
  diametro = igraph::diameter(g, directed = FALSE),
  distancia_media = igraph::mean_distance(g, directed = FALSE),
  transitividad_global = igraph::transitivity(g, type = "global"),
  transitividad_media = igraph::transitivity(g, type = "average", isolates = "zero"),
  asortatividad_grado = igraph::assortativity_degree(g, directed = FALSE)
)

write.table(metricas_globales, file = file.path(opt$output, "metricas_globales.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

cat("Métricas globales calculadas\n")

if (opt$modo == "rapido") {
  cat("Modo rápido finalizado sin ejecutar modelos nulos ni robustez.\n")
  cat("\nResultados guardados en:", opt$output, "\n")
  q("no")
}

# 4. Métricas por Nodo (solo Modo Completo)
# Closeness se calcula solo sobre la componente mayor (LCC)
main_comp_vids <- V(g)[comp_info$membership == which.max(comp_info$csize)]
g_main <- igraph::induced_subgraph(g, main_comp_vids)

closeness_main <- igraph::closeness(g_main)
closeness_all <- setNames(rep(NA, igraph::gorder(g)), V(g)$name)
closeness_all[names(closeness_main)] <- closeness_main

metricas_nodos <- data.frame(
  gene = V(g)$name,
  grado = igraph::degree(g),
  betweenness = igraph::betweenness(g, directed = FALSE),
  harmonic_centrality = igraph::harmonic_centrality(g),
  closeness_lcc = closeness_all
)

write.table(metricas_nodos, file = file.path(opt$output, "metricas_nodos.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# 5. Distribución de Grado
degree_vals <- igraph::degree(g)
fit_power <- igraph::fit_power_law(degree_vals)

pdf(file.path(opt$output, "distribucion_grado.pdf"), width = 8, height = 4, pointsize = 12)
par(mfrow = c(1, 2))
hist(degree_vals, main = "Distribución de Grado", xlab = "Grado", ylab = "Número de genes", col = "#56B4E9", border = "white")
box(bty = "l") # para que los ejes cubran toda la figura
deg_freq <- table(degree_vals)
plot(as.numeric(names(deg_freq)), as.numeric(deg_freq), log = "xy",
     main = paste("Log-Log (alpha =", round(fit_power$alpha, 2), ")"),
     xlab = "Grado (log)", ylab = "Frecuencia (log)", pch = 19, col = "#0072B2")
invisible(dev.off())

# 6. Modelos Nulos: de dos formas
# Con sample_gnm
n_v <- igraph::gorder(g)
n_e <- igraph::gsize(g)
obs_trans <- igraph::transitivity(g, type = "global")
obs_dist <- igraph::mean_distance(g, directed = FALSE)
obs_mod <- igraph::modularity(igraph::cluster_louvain(g))

null_trans <- numeric(opt$n_perm)
null_dist <- numeric(opt$n_perm)
null_mod <- numeric(opt$n_perm)

for (i in 1:opt$n_perm) {
  g_null <- igraph::sample_gnm(n_v, n_e, directed = FALSE)
  null_trans[i] <- igraph::transitivity(g_null, type = "global")
  null_dist[i] <- igraph::mean_distance(g_null, directed = FALSE)
  null_mod[i] <- igraph::modularity(igraph::cluster_louvain(g_null))
}

# p-valor empírico: sumamos 1 arriba y abajo para contar también la red observada
p_empirico <- function(n_extremos, n_perm) (1 + n_extremos) / (n_perm + 1)

p_trans <- p_empirico(sum(null_trans >= obs_trans), opt$n_perm)
p_dist <- p_empirico(sum(null_dist <= obs_dist), opt$n_perm)
p_mod <- p_empirico(sum(null_mod >= obs_mod), opt$n_perm)

# Texto del p-valor para los títulos. Con n permutaciones el mínimo posible es 1/(n+1),
# así que en ese caso ponemos "p <=" porque el valor real podría ser aún menor
texto_p <- function(p, n_perm) {
  if (p <= 1 / (n_perm + 1)) return(paste("p <=", signif(1 / (n_perm + 1), 2)))
  paste("p =", round(p, 4))
}

pdf(file.path(opt$output, "modelos_nulos_histogramas.pdf"), width = 9, height = 3, pointsize = 12)
par(mfrow = c(1, 3))

hist(null_trans, main = paste0("Transitividad (", texto_p(p_trans, opt$n_perm), ")"), xlab = "Transitividad Nula", ylab = "Frecuencia", col = "#56B4E9", border = "white",
     xlim = range(c(null_trans, obs_trans)))
box(bty = "l")
abline(v = obs_trans, col = "#0072B2", lwd = 2)

hist(null_dist, main = paste0("Distancia Media (", texto_p(p_dist, opt$n_perm), ")"), xlab = "Distancia Nula", ylab = "Frecuencia", col = "#56B4E9", border = "white",
     xlim = range(c(null_dist, obs_dist)))
box(bty = "l")
abline(v = obs_dist, col = "#0072B2", lwd = 2)

hist(null_mod, main = paste0("Modularidad (", texto_p(p_mod, opt$n_perm), ")"), xlab = "Modularidad Nula", ylab = "Frecuencia", col = "#56B4E9", border = "white",
     xlim = range(c(null_mod, obs_mod)))
box(bty = "l")
abline(v = obs_mod, col = "#0072B2", lwd = 2)
invisible(dev.off())

# Y preservando secuencia de grados (rewire)

null_trans_rewire <- numeric(opt$n_perm)
null_dist_rewire  <- numeric(opt$n_perm)
null_mod_rewire   <- numeric(opt$n_perm)

for (i in seq_len(opt$n_perm)) {
  g_rewired <- igraph::rewire(g, with = igraph::keeping_degseq( niter = 10 * igraph::gsize(g)))

  null_trans_rewire[i] <- igraph::transitivity(g_rewired, type = "global")
  null_dist_rewire[i] <-igraph::mean_distance(g_rewired, directed = FALSE)
  null_mod_rewire[i] <-igraph::modularity(igraph::cluster_louvain(g_rewired))
}

p_trans_rewire <- p_empirico(sum(null_trans_rewire >= obs_trans), opt$n_perm)
p_dist_rewire <- p_empirico(sum(null_dist_rewire <= obs_dist), opt$n_perm)
p_mod_rewire <- p_empirico(sum(null_mod_rewire >= obs_mod), opt$n_perm)

resultados_nulos <- data.frame(
  metrica = c("transitividad", "distancia_media", "modularidad"),
  observado = c(obs_trans, obs_dist, obs_mod),
  p_gnm = c(p_trans, p_dist, p_mod),
  p_rewire = c(p_trans_rewire, p_dist_rewire, p_mod_rewire)
)

write.table(
  resultados_nulos, file = file.path(opt$output, "resultados_modelos_nulos.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

# 7. Prueba del módulo de enfermedad (opcional, dado por el argumento -g)
# Comprueba si los genes del fenotipo están más conectados entre sí en STRING que conjuntos aleatorios del mismo tamaño
# obtenidos de la red completa de string como referencia (obtenida en 02b_string_completo.R)

seed_genes <- NULL

if (!is.null(opt$genes)) {
  mapeo <- read.csv2(opt$genes, colClasses= "character")
  seed_genes <- unique(mapeo$STRING_id)
}

if (!is.null(seed_genes)) {
  g_ref <- readRDS(opt$referencia)
  g_ref <- igraph::delete_edges(g_ref, E(g_ref)[combined_score < opt$umbral])
  # quitamos las proteínas que se quedan sin interacciones a este umbral, si no los
  # conjuntos aleatorios cogerían muchos genes aislados y el test saldría demasiado significativo
  g_ref <- igraph::delete_vertices(g_ref, which(igraph::degree(g_ref) == 0))
  
  seed_genes_in_net <- intersect(seed_genes, V(g_ref)$name)

  if (length(seed_genes_in_net) > 1) {
    g_seed_sub <-igraph::induced_subgraph(g_ref, seed_genes_in_net)
    obs_seed_lcc <- max(igraph::components(g_seed_sub)$csize)
    background_genes <- V(g_ref)$name
    n_seeds <- length(seed_genes_in_net)
    
    set.seed(opt$semilla)

    null_seed_lcc <- replicate(opt$n_perm, {
        rand_nodes <- sample(background_genes, n_seeds, replace = FALSE)
        g_rand_sub <- igraph::induced_subgraph(g_ref, rand_nodes)
        max(igraph::components(g_rand_sub)$csize)
      }
    )

    p_val_disease_module <- p_empirico(sum(null_seed_lcc >= obs_seed_lcc), opt$n_perm)

    res_disease_module <-
      data.frame(genes_en_red = n_seeds, obs_lcc_size = obs_seed_lcc,
        mean_null_lcc = mean(null_seed_lcc), p_value = p_val_disease_module)

    write.table(res_disease_module,
      file = file.path(opt$output, "disease_module_test.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

    pdf(file.path(opt$output, "disease_module_test.pdf"), pointsize = 12)
    hist(null_seed_lcc, main = "",
      xlab = "LCC aleatoria", ylab = "Frecuencia", col = "#56B4E9", border = "white",
      xlim = c(0, max(c(null_seed_lcc, obs_seed_lcc))))
    box(bty = "l")

    abline(v = obs_seed_lcc, col = "#0072B2", lwd = 2)
    text(obs_seed_lcc, par("usr")[4] * 0.95, texto_p(p_val_disease_module, opt$n_perm), pos = 2, col = "#0072B2")
    invisible(dev.off())
  }
}

# 8. Análisis de Robustez (Ataque a Hubs vs. Azar)
simular_robustez <- function(graph, modo = "hub") {
  g_temp <- graph
  sizes <- numeric(igraph::gorder(graph))
  sizes[1] <- max(igraph::components(g_temp)$csize)
  
  for (step in 2:igraph::gorder(graph)) {
    if (modo == "hub") {
      node_to_remove <- names(which.max(igraph::degree(g_temp)))
    } else {
      node_to_remove <- sample(V(g_temp)$name, 1)
    }
    g_temp <- igraph::delete_vertices(g_temp, node_to_remove)
    sizes[step] <- if (igraph::gorder(g_temp) > 0) max(igraph::components(g_temp)$csize) else 0
  }
  return(sizes / igraph::gorder(graph))
}

# Función para simular robustez y promediar resultados
simular_robustez_random_promedio <- function(graph, n_sim = 100) {
  n_nodes <- igraph::gorder(graph)

  mat_results <-matrix(0, nrow = n_sim, ncol = n_nodes)

  for (s in seq_len(n_sim)) {
    g_temp <- graph
    order_random <- sample(V(graph)$name)
    mat_results[s, 1] <- max(igraph::components(g_temp)$csize)

    for (step in 2:n_nodes) {
      g_temp <- igraph::delete_vertices(g_temp, order_random[step - 1])
      mat_results[s, step] <- if (igraph::gorder(g_temp) > 0) {
          max(igraph::components(g_temp)$csize)
        } else {0}
    }
  }

  colMeans(mat_results) / n_nodes
}

# Ejecución de simulaciones de robustez
frac_hubs <- simular_robustez(g, modo = "hub")
frac_random <- simular_robustez_random_promedio(g, n_sim = 100)

# el primer punto es con 0 nodos quitados y el último con n-1
x_robustez <- (seq_along(frac_hubs) - 1) / length(frac_hubs)

pdf(file.path(opt$output, "robustez_red.pdf"), width = 6, height = 5, pointsize = 12)
plot(x_robustez, frac_hubs, type = "l", col = "#0072B2", lwd = 2,
     xlab = "Proporción de nodos retirados", ylab = "Fracción Componente Mayor")
lines(x_robustez, frac_random, col = "#56B4E9", lwd = 2, lty = 2)
legend("topright", legend = c("Ataque a Hubs", "Remoción Aleatoria"),
       col = c("#0072B2", "#56B4E9"), lty = c(1, 2), lwd = 2)
invisible(dev.off())

cat("\nResultados guardados en:", opt$output, "\n")