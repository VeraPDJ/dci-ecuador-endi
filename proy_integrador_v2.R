# =============================================================================
#  UNIVERSIDAD CENTRAL DEL ECUADOR - FACULTAD DE CIENCIAS
#  Maestría en Estadística, mención Ciencia de Datos e Inteligencia Artificial
#  Módulo: Minería de Datos (MECDIA0201)
#  Docente: Ing. Livino Armijos Toro, Ph.D.
#
#  PROYECTO INTEGRADOR. Factores asociados a la desnutrición crónica infantil (DCI)
#  y perfiles de vulnerabilidad en Ecuador: validación temporal con las tres rondas
#  de la ENDI (INEC) y contraste con la agenda mediática.
#  Elaborado por: Danilo J. Vera-Ponce
#
#  Un solo script que se ejecuta por bloques
#  (PASO) y cada fase guarda sus resultados en salidas/*.rds; los informes (informe_proyecto.qmd y
#  presentacion_proyecto.qmd) solo leen esos archivos y no vuelven a correr modelos.
#
#    PASO 0   Paquetes, opciones, funciones y dominios de variables
#    TEMA 1   Preparación de los datos
#      PASO 1   Armonización de las tres rondas y recálculo de la DCI (OMS 2006)
#      PASO 2   Exploración, calidad, faltantes y atípicos
#      PASO 3   Partición sin fuga (temporal y agrupada por UPM) y receta
#    TEMA 2   Clasificación y validación de modelos
#      PASO 4   Comparación inicial de clasificadores
#      PASO 5   Clases desbalanceadas: remuestreo frente a umbral
#      PASO 6   Ajuste por validación cruzada, comparación Nadeau-Bengio, umbral, evaluación en R3
#    TEMA 3   Agrupamiento
#      PASO 7   Perfiles de hogares con Gower, PAM y Ward
#    TEMA 4   Datos no estructurados
#      PASO 8   Corpus de noticias (Google Noticias RSS; opcional, necesita internet)
#      PASO 9   Análisis de texto e integración con el modelo y los perfiles
#    PASO 10  Figuras
#
#  Uso:  Rscript proyecto_integrador.R     (o por bloques desde RStudio)
#  Bases: rutas_completas del PASO 0 (formato .rds del INEC en data/BDD_ENDI_R*_rds/).
#  Si un bloque ya se ejecutó, sus resultados están en salidas/ y el ajuste de hiperparámetros se reutiliza
#  (salidas/tuning_*.rds); borre esos archivos si cambia la malla.
#  Semilla fija 2026. Rutas relativas a la carpeta del proyecto.
# =============================================================================

# -----------------------------------------------------------------------------
# PASO 0. Paquetes, opciones, funciones auxiliares y rutas de datos
# -----------------------------------------------------------------------------
# install.packages(c("tidyverse", "tidymodels", "haven", "ranger", "xgboost", "glmnet",
#                    "doParallel", "cluster", "mclust", "tidytext", "topicmodels", "stopwords",
#                    "SnowballC", "Matrix", "slam", "patchwork", "ggrepel", "jsonlite",
#                    "xml2", "lubridate", "themis", "kknn", "rpart", "syuzhet", "arules", "workflowsets"))
suppressPackageStartupMessages({
  library(tidyverse); library(haven); library(tidymodels); library(doParallel)
  library(cluster); library(tidytext); library(topicmodels); library(Matrix); library(patchwork)
})
tidymodels_prefer()
set.seed(2026)
options(warn = 1)
# Núcleos para el ajuste de hiperparámetros (equipo con 8 núcleos físicos y 16 lógicos)
N_NUCLEOS <- as.integer(Sys.getenv("N_NUCLEOS", "8"))
for (d in c("data", "figuras", "salidas")) dir.create(d, showWarnings = FALSE)

guardar <- function(g, archivo, w = 7, h = 4.2) {      # guarda una figura en figuras/
  ggsave(file.path("figuras", archivo), g, width = w, height = h, dpi = 200, bg = "white")
}

# Colores institucionales (UCE)
azul_uce <- "#1856A1"; marino_uce <- "#1F1E3E"; gris_uce <- "#C2C3C8"; celeste <- "#7FA6D6"; naranja <- "#E07B39"

# ---- Funciones auxiliares -----------------------------------------------------------------------------

# ---- Formato de cifras para el texto en línea (coma decimal) --------------------
pc  <- function(x, d = 1) formatC(100 * x, format = "f", digits = d, decimal.mark = ",")
dec <- function(x, d = 3) formatC(x, format = "f", digits = d, decimal.mark = ",")
num <- function(x) formatC(x, format = "d", big.mark = " ")

# Calcula un objeto una sola vez y lo guarda en salidas/; los renderizados siguientes lo leen
cache <- function(archivo, expr) {
  if (file.exists(archivo)) return(readRDS(archivo))
  obj <- expr; saveRDS(obj, archivo); obj
}

# ---- Puntaje z de talla para la edad (patrones de crecimiento OMS 2006) ---------
# Tablas LMS mensuales: longitud (< 24 meses, medido acostado) y talla (>= 24 meses, de pie).
# M y S se interpolan linealmente por edad exacta; con L = 1, z = (talla / M - 1) / S.
# Se validó contra `dcronica` publicada por el INEC en R2 y R3 (ver PASO 2).
haz_oms <- function(talla_cm, edad_dias, sexo,
                    tabla = read_csv("data/oms_lhfa.csv", show_col_types = FALSE)) {
  mes <- pmin(pmax(edad_dias / 30.4375, 0), 60)
  M <- S <- rep(NA_real_, length(mes))
  for (sx in 1:2) for (tp in c("longitud", "talla")) {
    i <- which(sexo == sx & !is.na(mes) & (if (tp == "longitud") mes < 24 else mes >= 24))
    if (length(i) == 0) next
    t <- tabla |> filter(sexo == sx, tipo == tp)
    M[i] <- approx(t$mes, t$M, xout = mes[i], rule = 2)$y
    S[i] <- approx(t$mes, t$S, xout = mes[i], rule = 2)$y
  }
  z <- (talla_cm / M - 1) / S
  if_else(abs(z) > 6, NA_real_, z)   # valores biológicamente implausibles (|z| > 6, OMS): se descartan
}

# Promedio de hasta tres mediciones: si las dos primeras difieren más de 0,5 cm y existe
# una tercera, se promedian la tercera y la medición más cercana a ella.
prom_medidas <- function(m1, m2, m3) {
  usa3 <- !is.na(m1) & !is.na(m2) & abs(m1 - m2) > 0.5 & !is.na(m3)
  cerca <- if_else(abs(m1 - m3) <= abs(m2 - m3), m1, m2)
  res <- if_else(usa3, (cerca + m3) / 2, (m1 + m2) / 2)
  coalesce(res, m1, m2)
}

# ---- Recodificaciones ------------------------------------------------------------
# Sí/No; todo lo demás (NS/NR = 88, 3, 8, etc.) queda como faltante
yn <- function(x) factor(case_when(as.numeric(x) == 1 ~ "Sí", as.numeric(x) == 2 ~ "No"),
                         levels = c("Sí", "No"))
# Cuenta los "Sí" (código 1) de varias columnas; NA si todas son faltantes
cuenta_si <- function(df) {
  m <- as.matrix(map_dfc(df, as.numeric))
  n <- rowSums(m == 1, na.rm = TRUE)
  if_else(rowSums(!is.na(m)) == 0, NA_real_, n)
}

# ---- Lectura de las bases y ventanas de campo ----------------------------------------------------------
# Rutas de las bases completas de la ENDI (formato .rds publicado por el INEC)
rutas_completas <- list(
  R1 = c(personas = "data/BDD_ENDI_R1_rds/BDD_ENDI_R1_f1_personas.rds",
         hogar = "data/BDD_ENDI_R1_rds/BDD_ENDI_R1_f1_hogar.rds",
         mef = "data/BDD_ENDI_R1_rds/BDD_ENDI_R1_f2_mef.rds",
         lactancia = "data/BDD_ENDI_R1_rds/BDD_ENDI_R1_f2_lactancia.rds",
         salud_ninez = "data/BDD_ENDI_R1_rds/BDD_ENDI_R1_f2_salud_ninez.rds"),
  R2 = c(personas = "data/BDD_ENDI_R2_rds/BDD_ENDI_R2_f1_personas.rds",
         hogar = "data/BDD_ENDI_R2_rds/BDD_ENDI_R2_f1_hogar.rds",
         mef = "data/BDD_ENDI_R2_rds/BDD_ENDI_R2_f2_mef.rds",
         lactancia = "data/BDD_ENDI_R2_rds/BDD_ENDI_R2_f2_lactancia.rds",
         salud_ninez = "data/BDD_ENDI_R2_rds/BDD_ENDI_R2_f2_salud_ninez.rds"),
  R3 = c(personas = "data/BDD_ENDI_R3_rds/BDD_ENDI_R3_f1_personas.rds",
         hogar = "data/BDD_ENDI_R3_rds/BDD_ENDI_R3_f1_hogar.rds",
         mef = "data/BDD_ENDI_R3_rds/BDD_ENDI_R3_f2_mef.rds",
         lactancia = "data/BDD_ENDI_R3_rds/BDD_ENDI_R3_f2_lactancia.rds",
         salud_ninez = "data/BDD_ENDI_R3_rds/BDD_ENDI_R3_f2_salud_ninez.rds"))

leer_archivo <- function(ruta) switch(tolower(tools::file_ext(ruta)),
  rds = readRDS(ruta), dta = haven::read_dta(ruta), sav = haven::read_sav(ruta),
  csv = readr::read_delim(ruta, delim = ";", show_col_types = FALSE),
  stop("Extensión no soportada: ", ruta))

leer_ronda <- function(r) {            # r = "R1", "R2" o "R3"
  b <- map(rutas_completas[[r]], leer_archivo)
  map(b, ~ rename_with(.x, tolower))
}

# Ventanas de campo de cada ronda (para ubicar las noticias en el tiempo). R1 y R2 se traslapan en julio de 2023
# (campo de R1: jul-2022 a jul-2023; R2: jul-2023 a ago-2024); el corte se fija en el 15 de julio de 2023.
ventanas <- tibble::tibble(
  periodo = c("Previa a R1", "R1", "R2", "Entre R2 y R3", "R3", "Posterior a R3"),
  inicio  = as.Date(c("1900-01-01", "2022-07-01", "2023-07-16", "2024-09-01", "2025-08-01", "2026-10-01")),
  fin     = as.Date(c("2022-06-30", "2023-07-15", "2024-08-31", "2025-07-31", "2026-09-30", "2100-01-01")))
asigna_periodo <- function(fecha) {
  p <- map_chr(fecha, \(f) if (is.na(f)) NA_character_ else ventanas$periodo[which(f >= ventanas$inicio & f <= ventanas$fin)[1]])
  factor(p, levels = ventanas$periodo)
}



# ---- Dominios temáticos de los predictores (se reutilizan en el modelo y en el análisis de texto) -----
dominios <- tibble::tribble(
  ~variable,              ~dominio,
  "edad_meses",           "Niño: edad y sexo",
  "sexo",                 "Niño: edad y sexo",
  "registro_civil",       "Niño: edad y sexo",
  "ctrl_prenatal",        "Control prenatal y micronutrientes",
  "sem_primer_ctrl",      "Control prenatal y micronutrientes",
  "n_ctrl_prenatales",    "Control prenatal y micronutrientes",
  "consejeria_prenatal_n","Control prenatal y micronutrientes",
  "acido_folico",         "Control prenatal y micronutrientes",
  "hierro_embarazo",      "Control prenatal y micronutrientes",
  "embarazo_deseado",     "Madre y composición del hogar",
  "parto_lugar",          "Parto y recién nacido",
  "parto_atendido",       "Parto y recién nacido",
  "cesarea",              "Parto y recién nacido",
  "gestacion_sem",        "Parto y recién nacido",
  "bajo_peso_nacer",      "Parto y recién nacido",
  "tamizaje_neonatal",    "Parto y recién nacido",
  "control_posparto",     "Parto y recién nacido",
  "piel_con_piel",        "Lactancia y alimentación",
  "lactancia_1h",         "Lactancia y alimentación",
  "cuidador",             "Lactancia y alimentación",
  "eda",                  "Salud infantil, vacunas y suplementos",
  "ira",                  "Salud infantil, vacunas y suplementos",
  "vacunas_n",            "Salud infantil, vacunas y suplementos",
  "control_nino_sano",    "Salud infantil, vacunas y suplementos",
  "carnet",               "Salud infantil, vacunas y suplementos",
  "desparasitado",        "Salud infantil, vacunas y suplementos",
  "hierro_mmn",           "Salud infantil, vacunas y suplementos",
  "vitamina_a",           "Salud infantil, vacunas y suplementos",
  "agua_vivienda",        "Agua, saneamiento e higiene",
  "agua_proveedor",       "Agua, saneamiento e higiene",
  "agua_beber",           "Agua, saneamiento e higiene",
  "agua_tratamiento",     "Agua, saneamiento e higiene",
  "saneamiento",          "Agua, saneamiento e higiene",
  "basura",               "Agua, saneamiento e higiene",
  "lugar_lavado_manos",   "Agua, saneamiento e higiene",
  "jabon_lavado",         "Agua, saneamiento e higiene",
  "inseg_alimentaria",    "Inseguridad alimentaria",
  "quintil_n",            "Pobreza y programas sociales",
  "pobreza_nbi",          "Pobreza y programas sociales",
  "hogar_bdh",            "Pobreza y programas sociales",
  "hogar_bono1000",       "Pobreza y programas sociales",
  "cdi",                  "Pobreza y programas sociales",
  "cnh",                  "Pobreza y programas sociales",
  "internet",             "Pobreza y programas sociales",
  "vivienda_tipo",        "Vivienda",
  "techo",                "Vivienda",
  "paredes",              "Vivienda",
  "piso",                 "Vivienda",
  "luz_publica",          "Vivienda",
  "cocina_combustible",   "Vivienda",
  "vivienda_tenencia",    "Vivienda",
  "hacinamiento",         "Vivienda",
  "madre_edad_parto",     "Madre y composición del hogar",
  "madre_adolescente",    "Madre y composición del hogar",
  "madre_instr",          "Madre y composición del hogar",
  "madre_est_civil",      "Madre y composición del hogar",
  "n_hijos_vivos",        "Madre y composición del hogar",
  "n_miembros",           "Madre y composición del hogar",
  "n_menores5",           "Madre y composición del hogar",
  "area",                 "Territorio",
  "region",               "Territorio",
  "altitud_m",            "Territorio")

vars_pred <- dominios$variable

# Para el informe: configuración usada (el .qmd no ejecuta este script)
saveRDS(list(dominios = dominios, vars_pred = vars_pred), "salidas/config.rds")

# =============================================================================
#  TEMA 1. PREPARACIÓN DE LOS DATOS
# =============================================================================


# -----------------------------------------------------------------------------
# PASO 1. Armonización de las rondas y recálculo de la DCI
# -----------------------------------------------------------------------------
# Una fila por niño menor de 5 años con talla medida; categorías armonizadas entre rondas; DCI = talla para la edad
# < -2 DE (OMS 2006), recalculada en las tres rondas (R1 no trae dcronica) y validada contra la publicada por el INEC.
# Salidas: salidas/base_analitica.rds, salidas/validacion_haz.rds

etiq <- function(x) if (is.null(attr(x, "labels"))) as.character(x) else as.character(haven::as_factor(x))

# Número de vacunas con dosis registrada (carné) o declarada por la madre, sobre 22 dosis posibles
n_vacunas <- function(df) {
  a <- as.matrix(map_dfc(select(df, matches("^f2_s4j_501_a_[a-v]$")), as.numeric))
  b <- as.matrix(map_dfc(select(df, matches("^f2_s4j_501_b_[a-v]$")), as.numeric))
  ok <- (a == 1) | (b == 1)
  if_else(rowSums(!is.na(a)) + rowSums(!is.na(b)) == 0, NA_real_, rowSums(ok, na.rm = TRUE))
}

armonizar_ronda <- function(r) {
  b <- leer_ronda(r); n_r <- as.integer(str_sub(r, 2))
  p <- b$personas; h <- b$hogar; s <- b$salud_ninez; m <- b$mef

  # ---- Composición del hogar y bonos (todos los miembros) -----------------------------------
  bdh <- if (n_r < 3) p$f1_s2_21 else p$f1_s2_21_1             # el bono cambia de variable en la R3
  comp <- p |>
    mutate(es_bdh = as.numeric(bdh) == 1, es_b1000 = as.numeric(f1_s2_25) == 1) |>
    group_by(id_hogar) |>
    summarise(n_miembros = n(), n_menores5 = sum(edaddias < 1826, na.rm = TRUE),
              hogar_bdh = any(es_bdh, na.rm = TRUE), hogar_bono1000 = any(es_b1000, na.rm = TRUE),
              .groups = "drop")

  # ---- Madre: instrucción y estado civil (personas) y edad, paridad (mef) -------------------
  madre <- p |> filter(!is.na(id_mef)) |>
    transmute(id_mef,
              madre_instr = factor(as.numeric(nivins_mef), 1:3, c("Básica o ninguna", "Media/Bachillerato", "Superior")),
              madre_est_civil = factor(case_when(as.numeric(f1_s1_18) %in% c(1, 5) ~ "Unida/casada",
                                                 as.numeric(f1_s1_18) %in% 2:4 ~ "Separada/divorciada/viuda",
                                                 as.numeric(f1_s1_18) == 6 ~ "Soltera"),
                                       levels = c("Unida/casada", "Separada/divorciada/viuda", "Soltera"))) |>
    distinct(id_mef, .keep_all = TRUE)
  mef <- m |> transmute(id_mef, madre_edad = as.numeric(f2_s1_101), n_hijos_vivos = as.numeric(f2_s2_233_4)) |>
    distinct(id_mef, .keep_all = TRUE)

  # ---- Niños < 5 años con talla medida y su puntaje z ----------------------------------------
  tiene_pub <- "dcronica" %in% names(p)
  ninos <- p |>
    filter(edaddias < 1826, as.numeric(f1_s5_1) == 1) |>
    mutate(talla_cm = coalesce(prom_medidas(f1_s5_5_1, f1_s5_5_2, f1_s5_5_3),
                               prom_medidas(f1_s5_6_1, f1_s5_6_2, f1_s5_6_3)),
           nac = as.Date(sprintf("%04d-%02d-%02d", as.integer(f1_s5_2_3), as.integer(f1_s5_2_2), as.integer(f1_s5_2_1))),
           med = as.Date(sprintf("%04d-%02d-%02d", as.integer(f1_s5_3_3), as.integer(f1_s5_3_2), as.integer(f1_s5_3_1))),
           edad_med_dias = as.numeric(med - nac),
           haz = haz_oms(talla_cm, edad_med_dias, as.numeric(f1_s1_2)),
           dci_oms = as.integer(haz < -2),
           dci_pub = if (tiene_pub) as.integer(dcronica) else NA_integer_,
           dci = coalesce(dci_pub, dci_oms))

  ninos |>
    transmute(ronda = r, id_upm, id_hogar, id_per, fexp = as.numeric(fexp), estrato = as.character(estrato),
              fecha_entrevista = as.Date(sprintf("%04d-%02d-%02d", as.integer(fecha_anio), as.integer(fecha_mes), as.integer(fecha_dia))),
              haz, dci_oms, dci_pub, dci,
              edad_meses = edad_med_dias / 30.4375,
              sexo = factor(as.numeric(f1_s1_2), 1:2, c("Hombre", "Mujer")),
              etnia = factor(as.numeric(etnia), 1:5, c("Indígena", "Afroecuatoriana", "Montubia", "Mestiza", "Blanca/otra")),
              area = factor(as.numeric(area), 1:2, c("Urbana", "Rural")),
              region = factor(as.numeric(region), 1:3, c("Sierra", "Costa", "Amazonía")),
              provincia = etiq(prov),
              altitud_m = as.numeric(altitud),
              parroquia_prior = factor(as.numeric(parr_pri), 1:2, c("Priorizada", "No priorizada")),
              registro_civil = yn(f1_s1_5),
              quintil = factor(as.numeric(quintil), 1:5, paste0("Q", 1:5), ordered = TRUE),
              pobreza_ingreso = factor(as.numeric(pobreza), 0:1, c("No pobre", "Pobre")),
              pobreza_nbi = factor(as.numeric(nbi_1), 0:1, c("No pobre", "Pobre"))) |>
    # ---- salud de la niñez (embarazo, parto, enfermedad, vacunas, programas) -----------------
    left_join(s |> transmute(id_per, id_mef,
        embarazo_deseado = factor(case_when(as.numeric(f2_s4a_403) == 1 ~ "Deseado", as.numeric(f2_s4a_403) %in% 2:4 ~ "No deseado/no planeado"),
                                  levels = c("Deseado", "No deseado/no planeado")),
        ctrl_prenatal = yn(f2_s4b_404),
        sem_primer_ctrl = if_else(as.numeric(f2_s4b_405) %in% 1:45, as.numeric(f2_s4b_405), NA_real_),
        n_ctrl_prenatales = if_else(as.numeric(f2_s4b_404) == 2, 0, if_else(as.numeric(f2_s4b_406) %in% 1:40, as.numeric(f2_s4b_406), NA_real_)),
        acido_folico = yn(f2_s4b_409_a), hierro_embarazo = yn(f2_s4b_410_a),
        consejeria_prenatal_n = case_when(as.numeric(f2_s4b_427) == 2 ~ 0,
                                          as.numeric(f2_s4b_427) == 1 ~ cuenta_si(pick(starts_with("f2_s4b_428a_"))),
                                          TRUE ~ NA_real_),
        parto_lugar = factor(case_when(as.numeric(f2_s4c_429_a) %in% 1:8 ~ "Establecimiento de salud", as.numeric(f2_s4c_429_a) == 9 ~ "Domicilio",
                                       as.numeric(f2_s4c_429_a) == 10 ~ "Otro"), levels = c("Establecimiento de salud", "Domicilio", "Otro")),
        parto_atendido = factor(case_when(as.numeric(f2_s4c_430_a) %in% 1:4 ~ "Personal de salud", as.numeric(f2_s4c_430_a) %in% 5:8 ~ "Partera/familiar/otro"),
                                levels = c("Personal de salud", "Partera/familiar/otro")),
        cesarea = factor(as.numeric(f2_s4c_431), 1:2, c("Vaginal", "Cesárea")),
        gestacion_sem = if_else(as.numeric(f2_s4d_432) %in% 20:45, as.numeric(f2_s4d_432), NA_real_),
        piel_con_piel = yn(f2_s4d_435), lactancia_1h = yn(f2_s4d_436), tamizaje_neonatal = yn(f2_s4d_438),
        # el peso al nacer solo consta en el carné o en el recuerdo de la madre: 70 % de faltantes (ver informe)
        bajo_peso_nacer = factor(case_when(as.numeric(f2_s4d_444) %in% 500:2499 ~ "Sí", as.numeric(f2_s4d_444) %in% 2500:6500 ~ "No",
                                           as.numeric(f2_s4d_445) == 1 ~ "Sí", as.numeric(f2_s4d_445) == 2 ~ "No"), levels = c("Sí", "No")),
        carnet = factor(case_when(as.numeric(f2_s4d_439) == 1 ~ "Sí", as.numeric(f2_s4d_439) %in% 2:3 ~ "No/perdido"), levels = c("Sí", "No/perdido")),
        control_posparto = yn(f2_s4e_447), control_nino_sano = yn(f2_s4f_456),
        eda = yn(f2_s4g_471), ira = yn(f2_s4h_482), desparasitado = yn(f2_s4i_487),
        hierro_mmn = yn(f2_s4i_488), vitamina_a = yn(f2_s4i_498),
        vacunas_n = n_vacunas(pick(starts_with("f2_s4j_501_"))),
        cdi = yn(f2_s5_500), cnh = yn(f2_s5_506),
        cuidador = factor(case_when(as.numeric(f2_s5_512) == 1 ~ "Madre", as.numeric(f2_s5_512) %in% 2:7 ~ "Otro familiar/hogar",
                                    as.numeric(f2_s5_512) %in% 8:9 ~ "Niñera/solo", as.numeric(f2_s5_512) == 10 ~ "CDI"),
                          levels = c("Madre", "Otro familiar/hogar", "Niñera/solo", "CDI"))),
      by = "id_per") |>
    left_join(madre, by = "id_mef") |> left_join(mef, by = "id_mef") |>
    mutate(madre_edad_parto = madre_edad - floor(edad_meses / 12),
           madre_adolescente = factor(if_else(madre_edad_parto < 20, "Sí", "No"), levels = c("Sí", "No"))) |>
    # ---- hogar y vivienda ------------------------------------------------------------------------
    left_join(comp, by = "id_hogar") |>
    left_join(h |> transmute(id_hogar,
        vivienda_tipo = factor(case_when(as.numeric(f1_s3_2) == 1 ~ "Casa/villa", as.numeric(f1_s3_2) %in% 2:3 ~ "Departamento/cuarto",
                                         TRUE ~ "Mediagua/rancho/otro"),
                               levels = c("Casa/villa", "Departamento/cuarto", "Mediagua/rancho/otro")),
        techo = factor(case_when(as.numeric(f1_s3_3) %in% 1:2 ~ "Hormigón/fibrocemento", as.numeric(f1_s3_3) == 3 ~ "Zinc",
                                 as.numeric(f1_s3_3) == 4 ~ "Teja", as.numeric(f1_s3_3) %in% 5:6 ~ "Palma/otro")),
        paredes = factor(case_when(as.numeric(f1_s3_5) %in% 1:3 ~ "Hormigón/ladrillo/prefabricado", as.numeric(f1_s3_5) %in% 4:5 ~ "Adobe/madera",
                                   as.numeric(f1_s3_5) %in% 6:8 ~ "Caña/otro")),
        piso = factor(case_when(as.numeric(f1_s3_7) %in% 1:4 ~ "Adecuado", as.numeric(f1_s3_7) %in% 5:8 ~ "Precario (tabla/caña/tierra/otro)"),
                      levels = c("Adecuado", "Precario (tabla/caña/tierra/otro)")),
        agua_vivienda = factor(case_when(as.numeric(f1_s3_9) == 1 ~ "Tubería dentro de la vivienda", as.numeric(f1_s3_9) == 2 ~ "Tubería fuera, dentro del lote",
                                         as.numeric(f1_s3_9) %in% 3:4 ~ "Fuera del lote o sin tubería"),
                               levels = c("Tubería dentro de la vivienda", "Tubería fuera, dentro del lote", "Fuera del lote o sin tubería")),
        agua_proveedor = factor(case_when(as.numeric(f1_s3_10) == 1 ~ "Empresa pública", as.numeric(f1_s3_10) == 2 ~ "Junta de agua",
                                          as.numeric(f1_s3_10) == 3 ~ "Pozo", as.numeric(f1_s3_10) %in% 4:5 ~ "Tanquero/río/otro")),
        saneamiento = factor(case_when(as.numeric(f1_s3_11) == 1 ~ "Alcantarillado", as.numeric(f1_s3_11) %in% 2:3 ~ "Pozo séptico/biodigestor",
                                       as.numeric(f1_s3_11) == 4 ~ "Pozo ciego", as.numeric(f1_s3_11) %in% 5:7 ~ "Letrina/descarga directa/sin servicio"),
                             levels = c("Alcantarillado", "Pozo séptico/biodigestor", "Pozo ciego", "Letrina/descarga directa/sin servicio")),
        luz_publica = yn(f1_s3_12),
        basura = factor(case_when(as.numeric(f1_s3_14) %in% 1:2 ~ "Recolección", as.numeric(f1_s3_14) %in% 3:7 ~ "Quema/entierra/arroja/otra"),
                        levels = c("Recolección", "Quema/entierra/arroja/otra")),
        cocina_combustible = factor(case_when(as.numeric(f1_s3_20) %in% 1:3 ~ "Gas/electricidad", as.numeric(f1_s3_20) == 4 ~ "Leña/carbón",
                                              as.numeric(f1_s3_20) %in% 5:7 ~ "Otro/no cocina"),
                                    levels = c("Gas/electricidad", "Leña/carbón", "Otro/no cocina")),
        vivienda_tenencia = factor(case_when(as.numeric(f1_s3_21) %in% 1:3 ~ "Propia", as.numeric(f1_s3_21) == 4 ~ "Arrendada",
                                             as.numeric(f1_s3_21) %in% 5:6 ~ "Prestada/por servicios")),
        internet = yn(f1_s3_23), lugar_lavado_manos = yn(f1_s3_24), jabon_lavado = yn(f1_s3_26_a),
        cuartos_dormir = as.numeric(f1_s3_16),
        inseg_alim_n = cuenta_si(pick(starts_with("f1_s4_1_"))),
        agua_beber = factor(case_when(as.numeric(f1_s7_1) == 1 ~ "Red pública", as.numeric(f1_s7_1) %in% 5:6 ~ "Embotellada/funda",
                                      as.numeric(f1_s7_1) %in% 2:4 ~ "Pila/otra tubería/tanquero", as.numeric(f1_s7_1) %in% c(7, 9) ~ "Pozo o vertiente protegida",
                                      as.numeric(f1_s7_1) %in% c(8, 10:13) ~ "Fuente no protegida (río, lluvia, otra)")),
        agua_tratamiento = factor(case_when(as.numeric(f1_s7_23) == 1 ~ "Sin tratamiento", as.numeric(f1_s7_23) %in% 2:5 ~ "Con tratamiento (cloro, hervida, filtro)"),
                                  levels = c("Sin tratamiento", "Con tratamiento (cloro, hervida, filtro)"))),
      by = "id_hogar") |>
    mutate(hacinamiento = n_miembros / pmax(cuartos_dormir, 1),
           inseg_alimentaria = factor(case_when(inseg_alim_n == 0 ~ "Sin inseguridad", inseg_alim_n <= 3 ~ "Leve (1-3 ítems)", inseg_alim_n >= 4 ~ "Moderada/severa (4+ ítems)"),
                                      levels = c("Sin inseguridad", "Leve (1-3 ítems)", "Moderada/severa (4+ ítems)")),
           hogar_bdh = factor(if_else(hogar_bdh, "Sí", "No"), levels = c("Sí", "No")),
           hogar_bono1000 = factor(if_else(hogar_bono1000, "Sí", "No"), levels = c("Sí", "No")),
           prematuro = factor(if_else(gestacion_sem < 37, "Sí", "No"), levels = c("Sí", "No")))
}

base <- map(c("R1", "R2", "R3"), armonizar_ronda) |> bind_rows() |>
  mutate(ronda = factor(ronda, levels = c("R1", "R2", "R3")),
         dci_f = factor(if_else(dci == 1, "dci", "no_dci"), levels = c("dci", "no_dci")))

# Registro de excluidos: sin puntaje z válido (talla faltante o |z| > 6)
excluidos <- base |> filter(is.na(dci)) |> count(ronda, name = "n_sin_dci")
base <- base |> filter(!is.na(dci))

# Validación del cálculo propio de la DCI frente a la publicada por el INEC (R2 y R3)
validacion <- base |> filter(!is.na(dci_pub), !is.na(dci_oms)) |>
  group_by(ronda) |>
  summarise(n = n(), acuerdo = mean(dci_pub == dci_oms), prev_publicada = mean(dci_pub),
            prev_calculada = mean(dci_oms), .groups = "drop")

saveRDS(base, "salidas/base_analitica.rds")
saveRDS(list(validacion = validacion, excluidos = excluidos), "salidas/validacion_haz.rds")
message("Base analítica: ", nrow(base), " niños, ", ncol(base), " columnas")
print(validacion); print(excluidos)


# -----------------------------------------------------------------------------
# PASO 2. Exploración, calidad, faltantes y atípicos
# -----------------------------------------------------------------------------
# Antes de modelar se documenta qué hay en la base y qué decisiones se toman. Aquí solo se calcula y se guarda;
# el informe cita estas tablas. Salida: salidas/preparacion.rds

base <- readRDS("salidas/base_analitica.rds") |> mutate(quintil_n = as.numeric(quintil))

# 2.1 Calidad: unidad de análisis, duplicados y prevalencia por ronda
calidad <- list(
  n_por_ronda = base |> count(ronda),
  duplicados = sum(duplicated(base |> select(ronda, id_per))),
  prevalencia = base |> group_by(ronda) |> summarise(n = n(), prev = mean(dci), prev_pond = weighted.mean(dci, fexp), .groups = "drop"))

# 2.2 Faltantes: cuántos, dónde y de qué tipo (estructural u ocasional)
faltantes <- tibble(variable = vars_pred, pct_faltante = map_dbl(vars_pred, \(v) mean(is.na(base[[v]])))) |>
  left_join(dominios, by = "variable") |> arrange(desc(pct_faltante))
faltantes_ronda <- base |> group_by(ronda) |> summarise(across(all_of(vars_pred), \(x) mean(is.na(x))), .groups = "drop") |>
  pivot_longer(-ronda, names_to = "variable", values_to = "pct") |> filter(pct > 0.02) |> arrange(variable, ronda)

# 2.3 ¿Es el faltante informativo? Se compara la prevalencia de DCI entre filas con y sin dato (variables con > 2 % de faltantes)
mcar <- map_dfr(faltantes$variable[faltantes$pct_faltante > 0.02], \(v) {
  m <- is.na(base[[v]])
  tibble(variable = v, n_falta = sum(m), prev_dci_falta = mean(base$dci[m]), prev_dci_obs = mean(base$dci[!m]),
         p = tryCatch(suppressWarnings(prop.test(c(sum(base$dci[m]), sum(base$dci[!m])), c(sum(m), sum(!m)))$p.value), error = \(e) NA_real_))
})
# Decisión: los faltantes estructurales (no aplica la pregunta) se conservan como categoría propia ("sin dato") en las
# nominales y se imputan con la mediana en las numéricas, aprendida solo con el entrenamiento (ver la receta, PASO 3).

# 2.4 Atípicos: regla de Tukey (1,5 RIC) y z robusto (mediana y MAD) en las numéricas
numericas <- vars_pred[map_lgl(vars_pred, \(v) is.numeric(base[[v]]))]
atipicos <- map_dfr(numericas, \(v) {
  x <- base[[v]]; q <- quantile(x, c(.25, .75), na.rm = TRUE); r <- diff(q)
  zr <- if (mad(x, na.rm = TRUE) > 0) (x - median(x, na.rm = TRUE)) / mad(x, na.rm = TRUE) else rep(NA_real_, length(x))
  tibble(variable = v, minimo = min(x, na.rm = TRUE), maximo = max(x, na.rm = TRUE), n_tukey = sum(x < q[1] - 1.5 * r | x > q[2] + 1.5 * r, na.rm = TRUE),
         pct_tukey = mean(x < q[1] - 1.5 * r | x > q[2] + 1.5 * r, na.rm = TRUE), n_zrobusto = sum(abs(zr) > 3.5, na.rm = TRUE))
})
# Decisión: no se eliminan atípicos de los predictores (altitud, número de hijos o de miembros son valores reales, no errores);
# solo se descartan los puntajes z de talla biológicamente implausibles (|z| > 6, criterio OMS) al construir el desenlace (PASO 1).

# 2.5 Exploración bivariada respecto de la DCI: AUC univariante (numéricas) y V de Cramér (categóricas)
auc_univ <- function(x, y) { i <- !is.na(x); x <- x[i]; y <- y[i]; r <- rank(x); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
v_cramer <- function(x, y) { tab <- table(droplevels(factor(x)), y); tab <- tab[rowSums(tab) > 0, , drop = FALSE]
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic); as.numeric(sqrt(chi / (sum(tab) * (min(dim(tab)) - 1)))) }
asoc_num <- map_dfr(numericas, \(v) tibble(variable = v, auc = auc_univ(base[[v]], base$dci))) |> mutate(fuerza = abs(auc - 0.5)) |> arrange(desc(fuerza))
cats <- setdiff(vars_pred, numericas)
asoc_cat <- map_dfr(cats, \(v) tibble(variable = v, v_cramer = v_cramer(base[[v]], base$dci))) |> arrange(desc(v_cramer))
prev_grupo <- map_dfr(c("area", "region", "sexo", "quintil"), \(v) base |> mutate(nivel = as.character(.data[[v]])) |> group_by(nivel) |>
  summarise(n = n(), prev = weighted.mean(dci, fexp), .groups = "drop") |> mutate(variable = v, .before = 1))

preparacion <- list(calidad = calidad, faltantes = faltantes, faltantes_ronda = faltantes_ronda, mcar = mcar, atipicos = atipicos,
                    asoc_num = asoc_num, asoc_cat = asoc_cat, prev_grupo = prev_grupo)
saveRDS(preparacion, "salidas/preparacion.rds")
print(head(faltantes, 8)); print(mcar); print(head(asoc_num, 6)); print(head(asoc_cat, 6))


# -----------------------------------------------------------------------------
# PASO 3. Partición sin fuga y receta de preprocesamiento
# -----------------------------------------------------------------------------
# Partición TEMPORAL: R1 y R2 entrenan y ajustan; R3 se reserva para una única evaluación final. Dentro del entrenamiento,
# validación cruzada AGRUPADA por UPM (los niños de un mismo conglomerado nunca quedan a ambos lados). La receta se aprende
# solo con el entrenamiento y se aplica a R3 sin reajustarse. No entra ninguna variable del cálculo de la DCI (stopifnot).

base <- readRDS("salidas/base_analitica.rds") |> mutate(quintil_n = as.numeric(quintil))
stopifnot(!any(c("haz", "dci", "dci_oms", "dci_pub", "dci_f", "dcronica") %in% vars_pred))   # sin fuga
stopifnot(all(vars_pred %in% names(base)))

datos <- base |> select(ronda, id_per, id_upm, id_hogar, dci_f, all_of(vars_pred))
entren <- datos |> filter(ronda != "R3");  prueba <- datos |> filter(ronda == "R3")
upm_nuevas <- !(prueba$id_upm %in% entren$id_upm)       # UPM de R3 no vistas en el entrenamiento

receta <- function(df, one_hot = TRUE) {
  recipe(dci_f ~ ., data = df) |>
    update_role(ronda, id_per, id_upm, id_hogar, new_role = "id") |>
    step_unknown(all_nominal_predictors()) |>                 # faltante estructural = categoría propia
    step_novel(all_nominal_predictors()) |>
    step_other(all_nominal_predictors(), threshold = 0.02) |> # categorías con < 2 % se agrupan
    step_impute_median(all_numeric_predictors()) |>
    step_dummy(all_nominal_predictors(), one_hot = one_hot) |>
    step_zv(all_predictors()) |>
    step_normalize(all_numeric_predictors())
}
rec <- receta(entren)

# Validación cruzada agrupada por UPM (hermanos y vecinos nunca quedan a ambos lados)
set.seed(2026)
pliegues <- group_vfold_cv(entren, group = id_upm, v = 5)
n_ana <- nrow(analysis(pliegues$splits[[1]])); n_val <- nrow(assessment(pliegues$splits[[1]]))
n_solap <- sum(entren$id_upm %in% prueba$id_upm)    # niños de R1+R2 en UPM que reaparecen en R3 (se reporta también la evaluación en UPM no vistas)
message("Entrenamiento (R1+R2): ", nrow(entren), " | Prueba (R3): ", nrow(prueba), " | niños de R3 en UPM no vistas: ", sum(upm_nuevas))


# =============================================================================
#  TEMA 2. CLASIFICACIÓN Y VALIDACIÓN DE MODELOS
# =============================================================================

suppressPackageStartupMessages({ library(tidymodels); library(doParallel) })
tidymodels_prefer(); set.seed(2026); options(warn = 1)
registerDoParallel(N_NUCLEOS)

# ------------------------------------------------------------------------------------------------
# PASO 4. Primera comparación de clasificadores con parámetros fijos
# ------------------------------------------------------------------------------------------------
# Antes de ajustar hiperparámetros se comparan los modelos en un conjunto de validación DENTRO de R1+R2
# (partición agrupada por UPM). R3 no se toca. Sirve para ver el piso (regresión logística), el efecto de la flexibilidad
# (árbol, bagging, bosque, boosting, k-NN) y por qué el umbral de 0,5 no sirve con clases desbalanceadas.
suppressPackageStartupMessages({ library(themis); library(kknn) })
set.seed(2026)
div <- group_initial_split(entren, group = id_upm, prop = 0.8)
ajuste <- training(div); valid <- testing(div)
rec_a <- receta(ajuste); rec_lin <- receta(ajuste, one_hot = FALSE)
p_a <- ncol(bake(prep(rec_a), new_data = NULL, all_predictors()))
met_base <- metric_set(roc_auc, pr_auc, brier_class)
met_u <- metric_set(recall, precision, f_meas)
prev_val <- mean(valid$dci_f == "dci")
mc <- N_NUCLEOS
esp_base <- list(
  "Regresión logística" = list(rec = rec_lin, esp = logistic_reg() |> set_engine("glm")),
  "Árbol (CART)"        = list(rec = rec_a, esp = decision_tree(cost_complexity = 0.001, min_n = 30) |> set_engine("rpart") |> set_mode("classification")),
  "Bagging"             = list(rec = rec_a, esp = rand_forest(mtry = p_a, trees = 200, min_n = 30) |> set_engine("ranger", num.threads = mc, seed = 7) |> set_mode("classification")),
  "Bosque aleatorio"    = list(rec = rec_a, esp = rand_forest(mtry = floor(sqrt(p_a)), trees = 300, min_n = 30) |> set_engine("ranger", num.threads = mc, seed = 7) |> set_mode("classification")),
  "Boosting (XGBoost)"  = list(rec = rec_a, esp = boost_tree(trees = 400, tree_depth = 4, learn_rate = 0.05, min_n = 20, sample_size = 0.8) |>
                                 set_engine("xgboost", nthread = mc) |> set_mode("classification")),
  "k-NN (k = 101)"      = list(rec = rec_a, esp = nearest_neighbor(neighbors = 101, weight_func = "rectangular") |> set_engine("kknn") |> set_mode("classification")))
t_base <- list()
base_modelos <- imap_dfr(esp_base, \(m, nm) {
  message("  Comparación base: ", nm, "  (", format(Sys.time(), "%H:%M:%S"), ")"); t0 <- Sys.time()
  tr <- if (nm == "k-NN (k = 101)") slice_sample(ajuste, n = min(8000, nrow(ajuste))) else ajuste    # k-NN: submuestra de entrenamiento (costo cuadrático)
  f <- suppressWarnings(fit(workflow(m$rec, m$esp), tr))
  pr <- augment(f, new_data = valid)
  t_base[[nm]] <<- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  bind_rows(met_base(pr, truth = dci_f, .pred_dci), met_u(pr, truth = dci_f, estimate = .pred_class)) |> mutate(modelo = nm)
}) |> select(modelo, .metric, .estimate) |> pivot_wider(names_from = .metric, values_from = .estimate) |> arrange(desc(pr_auc))
base_modelos <- base_modelos |> mutate(prevalencia = prev_val, pr_auc_x_prev = pr_auc / prev_val)
print(base_modelos |> mutate(across(where(is.numeric), \(x) round(x, 3))))
# Lectura: con el umbral de 0,5 el recall es muy bajo en todos (la clase positiva es ~17 %); el AUC-PR, cuya línea base es la
# prevalencia, discrimina mejor entre modelos. Por eso el umbral se elige aparte (PASO 6) y la métrica principal es el AUC-PR.

# ------------------------------------------------------------------------------------------------
# PASO 5. Clases desbalanceadas: remuestrear frente a mover el umbral
# ------------------------------------------------------------------------------------------------
esp_xgb_b <- esp_base[["Boosting (XGBoost)"]]$esp
estrategias <- list("Original (umbral 0,5)" = rec_a,
                    "Submuestreo" = rec_a |> step_downsample(dci_f, under_ratio = 1, seed = 13),
                    "Sobremuestreo" = rec_a |> step_upsample(dci_f, over_ratio = 1, seed = 13),
                    "SMOTE" = rec_a |> step_smote(dci_f, over_ratio = 1, neighbors = 5, seed = 13))
desbalance_tab <- imap_dfr(estrategias, \(r, nm) {
  message("  Desbalance: ", nm, "  (", format(Sys.time(), "%H:%M:%S"), ")")
  pr <- augment(fit(workflow(r, esp_xgb_b), ajuste), new_data = valid)
  bind_rows(met_u(pr, truth = dci_f, estimate = .pred_class),
            tibble(.metric = "f2", .estimate = f_meas_vec(pr$dci_f, pr$.pred_class, beta = 2)),
            tibble(.metric = "roc_auc", .estimate = roc_auc_vec(pr$dci_f, pr$.pred_dci)),
            tibble(.metric = "pr_auc", .estimate = pr_auc_vec(pr$dci_f, pr$.pred_dci))) |> transmute(estrategia = nm, .metric, .estimate)
}) |> pivot_wider(names_from = .metric, values_from = .estimate)
# Original con el umbral que maximiza el F2 en este conjunto de validación (para la comparación; el umbral del modelo final se elige en PASO 6)
pr0 <- augment(fit(workflow(rec_a, esp_xgb_b), ajuste), new_data = valid)
u2 <- map_dfr(seq(0.05, 0.6, by = 0.01), \(u) { cl <- factor(if_else(pr0$.pred_dci >= u, "dci", "no_dci"), levels = c("dci", "no_dci"))
  tibble(umbral = u, recall = recall_vec(pr0$dci_f, cl), precision = precision_vec(pr0$dci_f, cl), f_meas = f_meas_vec(pr0$dci_f, cl), f2 = f_meas_vec(pr0$dci_f, cl, beta = 2)) })
desbalance_tab <- bind_rows(desbalance_tab, u2 |> slice_max(f2, n = 1, with_ties = FALSE) |> transmute(estrategia = paste0("Original, umbral F2 = ", umbral),
  recall, precision, f_meas, f2, roc_auc = roc_auc_vec(pr0$dci_f, pr0$.pred_dci), pr_auc = pr_auc_vec(pr0$dci_f, pr0$.pred_dci)))
print(desbalance_tab |> mutate(across(where(is.numeric), \(x) round(x, 3))))
# Lectura: remuestrear sube el recall a cambio de precisión y no mejora AUC-ROC ni AUC-PR (la capacidad de ordenar es la misma);
# mover el umbral logra lo mismo sin fabricar datos. Por eso el modelo final conserva los datos originales y elige el umbral por VC.


# ------------------------------------------------------------------------------------------------
# PASO 6. Ajuste por validación cruzada, comparación estadística, umbral y evaluación única en R3
# ------------------------------------------------------------------------------------------------
# Entrenamiento y ajuste con R1+R2; evaluación final única en R3. Regresión logística con red elástica, bosque aleatorio y XGBoost,
# con hiperparámetros ajustados por validación cruzada agrupada por UPM; comparación con partición aleatoria; subgrupos; importancia.
# Salidas: salidas/modelos.rds, salidas/modelo_final.rds

# 1. Modelos candidatos e hiperparámetros ----------------------------------------------------------
n_pred <- ncol(bake(prep(rec), new_data = NULL, all_predictors()))
espec <- list(
  glmnet = logistic_reg(penalty = tune(), mixture = tune()) |> set_engine("glmnet"),
  rf     = rand_forest(mtry = tune(), min_n = tune(), trees = 200) |>
             set_engine("ranger", num.threads = 1) |> set_mode("classification"),
  xgb    = boost_tree(trees = tune(), tree_depth = tune(), learn_rate = tune(), min_n = tune(),
                      loss_reduction = tune(), sample_size = tune(), mtry = tune()) |>
             set_engine("xgboost", nthread = 1) |> set_mode("classification"))
tam_grid <- c(glmnet = 15, rf = 6, xgb = 15)
metricas_vc <- metric_set(pr_auc, roc_auc, mn_log_loss)

wf <- map(espec, \(m) workflow() |> add_recipe(rec) |> add_model(m))
parametros <- map(wf, \(w) {
  p <- extract_parameter_set_dials(w)
  if ("mtry" %in% p$id) p <- p |> update(mtry = mtry(c(3L, as.integer(max(10, n_pred / 2)))))
  if ("sample_size" %in% p$id) p <- p |> update(sample_size = sample_prop(c(0.5, 1)))
  # penalización acotada: con valores altos todos los coeficientes se anulan y el modelo predice una constante
  if ("penalty" %in% p$id) p <- p |> update(penalty = penalty(c(-5, -1.5)))
  p
})

parametros$rf <- parametros$rf |> update(mtry = mtry(c(3L, 20L)), min_n = min_n(c(20L, 80L)))

parametros$xgb <- parametros$xgb |> update(trees = trees(c(100L, 600L)), tree_depth = tree_depth(c(2L, 6L)),
                                           learn_rate = learn_rate(c(-2.5, -0.8)))

res_vc <- list()
t_ajuste <- list()
for (k in names(wf)) {
  message("Ajustando ", k, " ...  (", format(Sys.time(), "%H:%M:%S"), ")"); t0 <- Sys.time()
  set.seed(2026)
  g <- grid_space_filling(parametros[[k]], size = tam_grid[[k]])
  res_vc[[k]] <- cache(paste0("salidas/tuning_", k, ".rds"),     # si ya se ajustó, se lee de disco
    tune_grid(wf[[k]], resamples = pliegues, grid = g, metrics = metricas_vc,
              control = control_grid(save_pred = TRUE, parallel_over = "everything")))
  t_ajuste[[k]] <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
}

mejor <- map(res_vc, select_best, metric = "pr_auc")
cv_tabla <- imap_dfr(res_vc, \(r, k) {
  collect_metrics(r) |> filter(.config == mejor[[k]]$.config) |>
    select(.metric, mean, std_err) |> mutate(modelo = k)
}) |> pivot_wider(names_from = .metric, values_from = c(mean, std_err))

# Comparación pareada de los dos mejores (por PR-AUC en VC) con la corrección de Nadeau y Bengio
orden <- cv_tabla |> arrange(desc(mean_pr_auc)) |> pull(modelo)
por_pliegue <- \(k, met) collect_metrics(res_vc[[k]], summarize = FALSE) |>
  filter(.config == mejor[[k]]$.config, .metric == met) |> arrange(id) |> pull(.estimate)
comp_nb <- map_dfr(c("pr_auc", "roc_auc"), \(met) {
  d <- por_pliegue(orden[1], met) - por_pliegue(orden[2], met)
  k <- length(d); t_nb <- mean(d) / sqrt((1 / k + n_val / n_ana) * var(d))
  tibble(metrica = met, modelos = paste(orden[1:2], collapse = " vs "), dif_media = mean(d),
         t_ingenua = mean(d) / sqrt(var(d) / k), t_nb = t_nb, p_nb = 2 * pt(-abs(t_nb), k - 1))
})

# ------------------------------------------------------------------------------------------------
# 2. Ajuste final en R1+R2, umbral desde VC y evaluación única en R3 ------------------------------
# ------------------------------------------------------------------------------------------------
final <- imap(wf, \(w, k) finalize_workflow(w, mejor[[k]]) |> fit(entren))
pred_prueba <- imap(final, \(f, k) bind_cols(prueba |> select(ronda, id_per, id_upm, dci_f),
                                            predict(f, prueba, type = "prob") |> select(.pred_dci)) |> mutate(modelo = k))

# Umbral elegido SOLO con las predicciones fuera de pliegue (VC) del mejor modelo por PR-AUC
oof <- collect_predictions(res_vc[[orden[1]]], parameters = mejor[[orden[1]]]) |> select(.pred_dci, dci_f)
rejilla <- seq(0.02, 0.8, by = 0.005)
curva_u <- map_dfr(rejilla, \(u) {
  pr <- factor(if_else(oof$.pred_dci >= u, "dci", "no_dci"), levels = c("dci", "no_dci"))
  tibble(umbral = u, recall = sens_vec(oof$dci_f, pr), precision = precision_vec(oof$dci_f, pr),
         f1 = f_meas_vec(oof$dci_f, pr), f2 = f_meas_vec(oof$dci_f, pr, beta = 2), esp = spec_vec(oof$dci_f, pr))
})
u_f1 <- curva_u |> slice_max(f1, n = 1, with_ties = FALSE) |> pull(umbral)
u_rec70 <- curva_u |> filter(recall >= 0.70) |> slice_max(umbral, n = 1, with_ties = FALSE) |> pull(umbral)
u_f2 <- curva_u |> slice_max(f2, n = 1, with_ties = FALSE) |> pull(umbral)
# Regla de costos: se predice DCI si p >= c_FP / (c_FP + c_FN). SUPUESTO EXPLÍCITO (decisión de política, ajustable): dejar sin
# detectar a un niño con DCI cuesta COSTO_FN_FP veces más que visitar a un niño sin DCI.
COSTO_FN_FP <- 5
u_costo <- 1 / (1 + COSTO_FN_FP)
umbrales <- c(f1 = u_f1, recall70 = u_rec70, f2 = u_f2, costo = u_costo)


met_clase <- metric_set(accuracy, precision, recall, specificity, f_meas)
eval_modelo <- function(p, u = u_f1) {
  cl <- p |> mutate(.pred = factor(if_else(.pred_dci >= u, "dci", "no_dci"), levels = c("dci", "no_dci")))
  bind_rows(roc_auc(p, dci_f, .pred_dci), pr_auc(p, dci_f, .pred_dci), mn_log_loss(p, dci_f, .pred_dci),
            met_clase(cl, truth = dci_f, estimate = .pred))
}
prev_prueba <- mean(prueba$dci_f == "dci")
metricas_prueba <- map_dfr(pred_prueba, \(p) eval_modelo(p) |> mutate(modelo = p$modelo[1], umbral = "F1 (VC)")) |>
  bind_rows(map_dfr(pred_prueba, \(p) eval_modelo(p, u_rec70) |> mutate(modelo = p$modelo[1], umbral = "Recall 70 % (VC)")))

metricas_prueba <- bind_rows(metricas_prueba,
  map_dfr(pred_prueba, \(p) eval_modelo(p, u_f2) |> mutate(modelo = p$modelo[1], umbral = "F2 (VC)")),
  map_dfr(pred_prueba, \(p) eval_modelo(p, u_costo) |> mutate(modelo = p$modelo[1], umbral = paste0("Costo FN:FP = ", COSTO_FN_FP, ":1"))))

# Línea base: regresión logística solo con edad y sexo (el piso que debe superar cualquier modelo)
lb <- logistic_reg() |> set_engine("glm") |> fit(dci_f ~ edad_meses + sexo, data = entren)
p_lb <- bind_cols(prueba |> select(dci_f), predict(lb, prueba, type = "prob") |> select(.pred_dci)) |> mutate(modelo = "base")
lb_metricas <- bind_rows(roc_auc(p_lb, dci_f, .pred_dci), pr_auc(p_lb, dci_f, .pred_dci)) |> mutate(modelo = "linea_base")

# Intervalos de confianza del 95 % por bootstrap por conglomerados (UPM) para el mejor modelo
set.seed(2026)
pm <- pred_prueba[[orden[1]]]
upms <- unique(pm$id_upm); idx <- split(seq_len(nrow(pm)), pm$id_upm)
boot <- map_dfr(1:200, \(b) {
  s <- unlist(idx[sample(as.character(upms), length(upms), replace = TRUE)], use.names = FALSE)
  d <- pm[s, ]; tibble(roc = roc_auc(d, dci_f, .pred_dci)$.estimate, pr = pr_auc(d, dci_f, .pred_dci)$.estimate)
})
ic_auc <- tibble(metrica = c("roc_auc", "pr_auc"),
                 inf = c(quantile(boot$roc, .025), quantile(boot$pr, .025)),
                 sup = c(quantile(boot$roc, .975), quantile(boot$pr, .975)))

# ------------------------------------------------------------------------------------------------
# 3. Validación temporal frente a partición aleatoria; UPM nuevas; sensibilidad -------------------
# ------------------------------------------------------------------------------------------------
mod_ganador <- orden[1]
ajusta_eval <- function(tr, te, etiqueta, rec_f = receta, wf_base = wf[[mod_ganador]]) {
  w <- wf_base |> update_recipe(rec_f(tr)) |> finalize_workflow(mejor[[mod_ganador]])
  p <- bind_cols(te |> select(dci_f), predict(fit(w, tr), te, type = "prob") |> select(.pred_dci))
  tibble(escenario = etiqueta, n_train = nrow(tr), n_test = nrow(te), prev_test = mean(te$dci_f == "dci"),
         roc_auc = roc_auc(p, dci_f, .pred_dci)$.estimate, pr_auc = pr_auc(p, dci_f, .pred_dci)$.estimate)
}
set.seed(2026)
part_al <- group_initial_split(entren, group = id_upm, prop = 0.8)
comparacion <- bind_rows(
  ajusta_eval(training(part_al), testing(part_al), "Aleatoria agrupada por UPM (80/20 dentro de R1+R2)"),
  ajusta_eval(entren |> filter(ronda == "R1"), entren |> filter(ronda == "R2"), "Temporal: R1 -> R2"),
  ajusta_eval(entren, prueba, "Temporal: R1+R2 -> R3 (evaluación principal)"),
  ajusta_eval(entren, prueba[upm_nuevas, ], "Temporal: R1+R2 -> R3, solo UPM no vistas"))
# Sensibilidad: efecto de incorporar la etnia (variable sensible) al modelo
dat_et <- base |> select(ronda, id_per, id_upm, id_hogar, dci_f, all_of(vars_pred), etnia)
sens_etnia <- ajusta_eval(dat_et |> filter(ronda != "R3"), dat_et |> filter(ronda == "R3"), "Con etnia como predictor")

# ------------------------------------------------------------------------------------------------
# 4. Desempeño por subgrupos en R3 (umbral de VC) ------------------------------------------------
# ------------------------------------------------------------------------------------------------
sub_vars <- base |> filter(ronda == "R3") |> select(id_per, area, region, sexo, etnia, quintil, parroquia_prior, edad_meses) |>
  mutate(edad_grupo = cut(edad_meses, c(-Inf, 12, 24, Inf), labels = c("0-11 m", "12-23 m", "24-59 m"), right = FALSE),
         quintil = as.character(quintil), etnia = as.character(etnia), area = as.character(area),
         region = as.character(region), sexo = as.character(sexo), parroquia_prior = as.character(parroquia_prior), edad_meses = NULL)
pm_s <- pm |> left_join(sub_vars, by = "id_per") |>
  mutate(pred = factor(if_else(.pred_dci >= u_f1, "dci", "no_dci"), levels = c("dci", "no_dci")))
subgrupos <- map_dfr(c("area", "region", "sexo", "etnia", "quintil", "edad_grupo", "parroquia_prior"), \(v) {
  pm_s |> mutate(nivel = as.character(.data[[v]])) |> filter(!is.na(nivel)) |> group_by(nivel) |>
    group_modify(\(d, k) tibble(n = nrow(d), prevalencia = mean(d$dci_f == "dci"),
      roc_auc = if (sum(d$dci_f == "dci") >= 10 && sum(d$dci_f != "dci") >= 10) roc_auc(d, dci_f, .pred_dci)$.estimate else NA_real_,
      recall = sens_vec(d$dci_f, d$pred), fpr = 1 - spec_vec(d$dci_f, d$pred), seleccionados = mean(d$pred == "dci"))) |>
    ungroup() |> mutate(variable = v, .before = 1)
})

# ------------------------------------------------------------------------------------------------
# 5. Importancia por permutación (variable y dominio) y coeficientes interpretables ---------------
# ------------------------------------------------------------------------------------------------
perm_imp <- function(modelo, dat, grupos, reps = 5) {
  base_auc <- roc_auc(bind_cols(dat["dci_f"], predict(modelo, dat, type = "prob")), dci_f, .pred_dci)$.estimate
  imap_dfr(grupos, \(vs, nm) {
    caidas <- map_dbl(1:reps, \(i) { d <- dat; fil <- sample(nrow(d)); d[vs] <- d[fil, vs]
      base_auc - roc_auc(bind_cols(d["dci_f"], predict(modelo, d, type = "prob")), dci_f, .pred_dci)$.estimate })
    tibble(nombre = nm, caida_auc = mean(caidas), ee = sd(caidas) / sqrt(reps))
  })
}
set.seed(2026)
imp_var <- perm_imp(final[[mod_ganador]], prueba, set_names(vars_pred)  |> map(\(v) v)) |> arrange(desc(caida_auc)) |>
  left_join(dominios, by = c("nombre" = "variable"))
imp_dom <- perm_imp(final[[mod_ganador]], prueba, dominios |> group_split(dominio) |> set_names(map_chr(group_split(dominios, dominio), \(d) d$dominio[1])) |> map(\(d) d$variable)) |>
  arrange(desc(caida_auc)) |> rename(dominio = nombre)

coefs <- final$glmnet |> extract_fit_parsnip() |> tidy() |> filter(term != "(Intercept)", estimate != 0) |>
  mutate(razon_odds = exp(estimate)) |> arrange(desc(abs(estimate)))

# Calibración en R3 (deciles de riesgo)
calibracion <- pm |> mutate(decil = ntile(.pred_dci, 10)) |> group_by(decil) |>
  summarise(riesgo_medio = mean(.pred_dci), dci_observada = mean(dci_f == "dci"), n = n(), .groups = "drop")

# ------------------------------------------------------------------------------------------------
# 6. Guardar ---------------------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
resultado <- list(
  n = list(entren = nrow(entren), prueba = nrow(prueba), por_ronda = count(datos, ronda), n_pred_dummies = n_pred,
           n_pred_vars = length(vars_pred), n_upm_nuevas = sum(upm_nuevas), n_ana = n_ana, n_val = n_val),
  prev = list(entren = mean(entren$dci_f == "dci"), prueba = prev_prueba),
  cv_tabla = cv_tabla, mejor = mejor, t_ajuste = unlist(t_ajuste), orden = orden, comp_nb = comp_nb, tam_grid = tam_grid,
  tuning = map(res_vc, \(r) collect_metrics(r) |> filter(.metric %in% c("pr_auc", "roc_auc"))),
  umbrales = umbrales, curva_umbral = curva_u,
  metricas_prueba = metricas_prueba, linea_base = lb_metricas, ic_auc = ic_auc,
  pred_prueba = bind_rows(pred_prueba), comparacion = comparacion, sens_etnia = sens_etnia,
  subgrupos = subgrupos, imp_var = imp_var, imp_dom = imp_dom, coefs = coefs, calibracion = calibracion, base_modelos = base_modelos, desbalance = desbalance_tab, t_base = unlist(t_base), costo_fn_fp = COSTO_FN_FP)
saveRDS(resultado, "salidas/modelos.rds")
saveRDS(final[[mod_ganador]], "salidas/modelo_final.rds")
message("Mejor modelo en VC: ", mod_ganador)
print(cv_tabla); print(metricas_prueba |> filter(.metric %in% c("roc_auc", "pr_auc"), umbral == "F1 (VC)"))
print(comparacion)
stopImplicitCluster()



# =============================================================================
#  TEMA 3. AGRUPAMIENTO
# =============================================================================

# -----------------------------------------------------------------------------
# PASO 7. Agrupamiento y perfilado de hogares (sin usar la DCI)
# -----------------------------------------------------------------------------
# PAM con distancia de Gower y Ward; k con silueta y gap; perfiles ajustados con R1+R2 y R3 asignado a los medoides.
# Salida: salidas/cluster.rds

suppressPackageStartupMessages(library(cluster))
adjustedRandIndex <- mclust::adjustedRandIndex   # sin library(mclust): ocultaría purrr::map
set.seed(2026)

base <- readRDS("salidas/base_analitica.rds") |> mutate(quintil_n = as.numeric(quintil), id = row_number())
vars_cl <- c("area", "region", "altitud_m", "quintil_n", "pobreza_nbi", "saneamiento", "agua_vivienda", "piso",
             "hacinamiento", "inseg_alimentaria", "madre_instr", "madre_adolescente", "n_ctrl_prenatales",
             "parto_atendido", "hogar_bdh", "cocina_combustible", "internet")
X <- base |> select(all_of(vars_cl)) |> mutate(across(where(is.factor), \(f) factor(as.character(f))))
fit_idx <- which(base$ronda != "R3")                       # los perfiles se definen solo con R1 y R2
n_pam <- min(3000, length(fit_idx))
sub_idx <- sort(sample(fit_idx, n_pam))
D <- daisy(X[sub_idx, ], metric = "gower")                 # NA permitidos: se omiten en cada par
dm <- as.matrix(D)

# ---- Número de grupos: silueta (PAM y Ward) ------------------------------------------------------
ks <- 2:8
hc <- hclust(D, method = "ward.D2")
tab_k <- map_dfr(ks, \(k) {
  p <- pam(D, k = k, diss = TRUE); cl_w <- cutree(hc, k)
  tibble(k = k, sil_pam = p$silinfo$avg.width, sil_ward = mean(silhouette(cl_w, D)[, 3]),
         ari_pam_ward = adjustedRandIndex(p$clustering, cl_w), tam_min_pam = min(table(p$clustering)) / n_pam)
})

# ---- Estadístico gap: dispersión intra-grupo frente a datos de referencia con columnas permutadas -----
W_pam <- function(dmat, k) {
  p <- pam(as.dist(dmat), k = k, diss = TRUE)
  sum(map_dbl(split(seq_along(p$clustering), p$clustering), \(i) sum(dmat[i, i]) / (2 * length(i))))
}
n_gap <- min(1000, n_pam); B <- 15
ig <- sample(seq_len(n_pam), n_gap)
Wobs <- map_dbl(ks, \(k) W_pam(dm[ig, ig], k))
Wref <- map(seq_len(B), \(b) {
  Xr <- X[sub_idx[ig], ] |> mutate(across(everything(), \(v) sample(v)))   # destruye la estructura, conserva marginales
  dr <- as.matrix(daisy(Xr, metric = "gower")); map_dbl(ks, \(k) W_pam(dr, k)) })
Wref <- do.call(rbind, Wref)
gap <- colMeans(log(Wref)) - log(Wobs); sk <- apply(log(Wref), 2, sd) * sqrt(1 + 1 / B)
tab_k <- tab_k |> mutate(gap = gap, ee_gap = sk,
  gap_ok = c(gap[-length(gap)] >= gap[-1] - sk[-1], NA))      # regla de Tibshirani: menor k con gap(k) >= gap(k+1) - ee(k+1)
k_sil <- tab_k$k[which.max(tab_k$sil_pam)]
k_gap <- tab_k$k[which(tab_k$gap_ok)[1]]

# Elección de k. La silueta suele favorecer k = 2 (la gran división del país); para priorizar territorios se
# necesitan al menos 3 perfiles (criterio de decisión). Se elige el k >= 3 de mayor silueta PAM con grupos
# no triviales (>= 5 % de los niños) y se reporta también la partición de 2 grupos como referencia.
k_min <- 3
cand <- tab_k |> filter(k >= k_min, tam_min_pam >= 0.05)
k_final <- cand$k[which.max(cand$sil_pam)]
sil_k2 <- tab_k$sil_pam[tab_k$k == 2]

# ---- Ajuste final y asignación de todos los niños a los medoides -----------------------------------
rangos <- map_dbl(X |> select(where(is.numeric)), \(v) diff(range(v[sub_idx], na.rm = TRUE)))
gower_a <- function(dat, medoides) {          # Gower a mano (mismos rangos que daisy sobre la submuestra de ajuste)
  map(seq_len(nrow(medoides)), \(m) {
    d <- map(names(dat), \(v) {
      a <- dat[[v]]; b <- medoides[[v]][m]
      if (is.numeric(a)) abs(a - b) / rangos[[v]] else as.numeric(as.character(a) != as.character(b))
    })
    mat <- do.call(cbind, d); rowSums(mat, na.rm = TRUE) / pmax(rowSums(!is.na(mat)), 1)
  }) |> do.call(what = cbind)
}
asignar <- function(k) {
  p <- pam(D, k = k, diss = TRUE); med <- sub_idx[p$id.med]
  pf <- max.col(-gower_a(X, X[med, ]), ties.method = "first"); pf[sub_idx] <- p$clustering
  list(pam = p, medoides = med, perfil = pf)
}
fin <- asignar(k_final); pam_f <- fin$pam; med_idx <- fin$medoides; perfil <- fin$perfil
cl_ward <- cutree(hc, k_final)
fin2 <- asignar(2)

# ---- Estabilidad: bootstrap con Jaccard (lógica de clusterboot) ----------------------------------
set.seed(2026)
jacc <- function(a, b) length(intersect(a, b)) / length(union(a, b))
n_boot <- 50
estab <- map_dfr(seq_len(n_boot), \(b) {
  s <- sort(unique(sample(seq_len(n_pam), n_pam, replace = TRUE)))
  pb <- pam(as.dist(dm[s, s]), k = k_final, diss = TRUE)
  map_dfr(seq_len(k_final), \(g) {
    orig <- s[pam_f$clustering[s] == g]
    tibble(boot = b, grupo = g, jaccard = max(map_dbl(seq_len(k_final), \(h) jacc(orig, s[pb$clustering == h]))))
  })
}) |> group_by(grupo) |> summarise(jaccard_medio = mean(jaccard), recuperado = mean(jaccard > 0.75), .groups = "drop")

# ---- Perfilado: descriptores automáticos de cada perfil ---------------------------------------------
res <- base |> select(id, ronda, id_per, id_upm, fexp, dci, haz, provincia, area, region, parroquia_prior, etnia, quintil,
                      edad_meses, sexo) |> mutate(perfil = perfil, perfil_k2 = fin2$perfil, en_ajuste = id %in% sub_idx)
descr <- map_dfr(seq_len(k_final), \(g) {
  i <- perfil == g
  num <- map_dfr(names(select(X, where(is.numeric))), \(v) tibble(variable = v, nivel = "media",
            etiqueta = v, valor = mean(X[[v]][i], na.rm = TRUE), global = mean(X[[v]], na.rm = TRUE),
            efecto = (mean(X[[v]][i], na.rm = TRUE) - mean(X[[v]], na.rm = TRUE)) / sd(X[[v]], na.rm = TRUE)))
  fac <- map_dfr(names(select(X, where(is.character) | where(is.factor))), \(v) {
    a <- prop.table(table(X[[v]][i])); b <- prop.table(table(X[[v]]))
    nv <- names(b); tibble(variable = v, nivel = nv, etiqueta = paste0(v, " = ", nv), valor = as.numeric(a[nv]), global = as.numeric(b[nv]),
                           efecto = (valor - global) / sqrt(global * (1 - global)))
  })
  bind_rows(num, fac) |> mutate(perfil = g, .before = 1)
})
top_desc <- descr |> group_by(perfil) |> slice_max(abs(efecto), n = 5, with_ties = FALSE) |> ungroup()

# ---- Prevalencia de DCI por perfil (la DCI NO intervino en el agrupamiento) --------------------------
dci_perfil <- res |> group_by(perfil) |>
  summarise(n = n(), pct_ninos = n() / nrow(res), prev_dci = mean(dci), prev_dci_pond = weighted.mean(dci, fexp),
            .groups = "drop") |>
  left_join(res |> filter(ronda == "R3") |> group_by(perfil) |>
              summarise(n_r3 = n(), prev_dci_r3 = mean(dci), .groups = "drop"), by = "perfil") |>
  left_join(res |> filter(ronda != "R3") |> group_by(perfil) |>
              summarise(n_r12 = n(), prev_dci_r12 = mean(dci), .groups = "drop"), by = "perfil")
orden_riesgo <- dci_perfil |> arrange(desc(prev_dci)) |> pull(perfil)
dci_perfil <- dci_perfil |> mutate(rango_riesgo = match(perfil, orden_riesgo))
dci_k2 <- res |> group_by(perfil_k2) |> summarise(n = n(), prev_dci = mean(dci), .groups = "drop")

por_ronda <- res |> count(ronda, perfil) |> group_by(ronda) |> mutate(pct = n / sum(n)) |> ungroup()
cruz_prior <- res |> count(perfil, parroquia_prior) |> group_by(perfil) |> mutate(pct = n / sum(n)) |> ungroup()
cruz_etnia <- res |> count(perfil, etnia) |> group_by(perfil) |> mutate(pct = n / sum(n)) |> ungroup()
territorio <- res |> group_by(provincia) |> summarise(n = n(), prev_dci = mean(dci),
                  pct_perfil_riesgo = mean(perfil == orden_riesgo[1]), .groups = "drop") |> arrange(desc(pct_perfil_riesgo))

cluster <- list(vars = vars_cl, k_final = k_final, k_sil = k_sil, k_gap = k_gap, tab_k = tab_k, n_pam = n_pam, n_gap = n_gap,
  ari_final = adjustedRandIndex(pam_f$clustering, cl_ward),
  sil_pam = pam_f$silinfo$avg.width, sil_por_grupo = pam_f$silinfo$clus.avg.widths, sil_ward = mean(silhouette(cl_ward, D)[, 3]),
  estab = estab, descr = descr, top_desc = top_desc, dci_perfil = dci_perfil, orden_riesgo = orden_riesgo,
  por_ronda = por_ronda, cruz_prior = cruz_prior, cruz_etnia = cruz_etnia, territorio = territorio,
  k_min = k_min, sil_k2 = sil_k2, dci_k2 = dci_k2,
  asignacion = res |> select(id_per, ronda, perfil, en_ajuste), medoides = base[med_idx, c("ronda", "id_per", vars_cl)])

# ---- Validación adicional ----------------------------------------------------
# a) ¿Hay estructura? Estadístico de Hopkins en las variables numéricas (0,5 = sin estructura; cerca de 1 = agrupable)
hopkins_H <- function(Z, m = ceiling(0.1 * nrow(Z))) {
  d <- ncol(Z); i <- sample(nrow(Z), m); Dx <- as.matrix(dist(Z)); diag(Dx) <- Inf
  w <- apply(Dx[i, , drop = FALSE], 1, min)
  U <- sapply(seq_len(d), \(j) runif(m, min(Z[, j]), max(Z[, j])))
  u <- apply(U, 1, \(z) min(sqrt(colSums((t(Z) - z)^2)))); sum(u^d) / (sum(u^d) + sum(w^d))
}
Znum <- X[sub_idx, ] |> select(where(is.numeric)) |> drop_na() |> scale()
set.seed(2026); Znum <- Znum[sample(nrow(Znum), min(1500, nrow(Znum))), , drop = FALSE]
hopkins <- median(replicate(50, hopkins_H(Znum)))

# b) Comparación de particiones: ARI, información mutua normalizada (NMI) y variación de información (VI)
entropia <- \(x) { pr <- table(x) / length(x); -sum(pr * log(pr)) }
info_mutua <- \(a, b) { t <- table(a, b) / length(a); pa <- rowSums(t); pb <- colSums(t); sum(t[t > 0] * log(t[t > 0] / outer(pa, pb)[t > 0])) }
comp_part <- \(a, b) tibble(ARI = adjustedRandIndex(a, b), NMI = 2 * info_mutua(a, b) / (entropia(a) + entropia(b)), VI = entropia(a) + entropia(b) - 2 * info_mutua(a, b))
ii <- !is.na(base$dci[sub_idx])
comparacion_part <- bind_rows(
  comp_part(pam_f$clustering, cl_ward) |> mutate(par = "PAM frente a Ward (mismos hogares)"),
  comp_part(pam_f$clustering[ii], base$dci[sub_idx][ii]) |> mutate(par = "Perfiles PAM frente a la DCI (validación externa)"),
  comp_part(pam_f$clustering, as.character(base$parroquia_prior[sub_idx])) |> mutate(par = "Perfiles PAM frente a parroquia priorizada")) |> relocate(par)

# c) Reglas de asociación con consecuente fijo (DCI = sí), como complemento del perfilado
reglas_dci <- NULL
if (requireNamespace("arules", quietly = TRUE)) {
  tr_df <- X |> mutate(across(where(is.numeric), \(v) cut(v, quantile(v, c(0, 1/3, 2/3, 1), na.rm = TRUE), include.lowest = TRUE,
                                                          labels = c("baja", "media", "alta")))) |>
    mutate(across(everything(), \(v) factor(v))) |> mutate(DCI = factor(if_else(base$dci == 1, "sí", "no")))   # los ítems quedan "variable=nivel"
  trans <- methods::as(tr_df, "transactions")
  rr <- arules::apriori(trans, parameter = list(supp = 0.02, conf = 0.25, minlen = 2, maxlen = 3), appearance = list(rhs = "DCI=sí", default = "lhs"),
                        control = list(verbose = FALSE))
  rr <- rr[!arules::is.redundant(rr)]
  reglas_dci <- data.frame(regla = arules::labels(rr), arules::quality(rr)) |> as_tibble() |> arrange(desc(lift)) |> head(15)
}
cluster$validacion <- list(hopkins = hopkins, comparacion = comparacion_part, reglas_dci = reglas_dci)

saveRDS(cluster, "salidas/cluster.rds")
message("k elegido: ", k_final, " (silueta: ", k_sil, "; gap: ", k_gap, ")")
print(tab_k |> mutate(across(where(is.numeric), \(x) round(x, 3))))
print(dci_perfil |> mutate(across(where(is.numeric), \(x) round(x, 3)))); print(estab)



# =============================================================================
#  TEMA 4. DATOS NO ESTRUCTURADOS: TEXTO
# =============================================================================

# -----------------------------------------------------------------------------
# PASO 8. Corpus de noticias (Google Noticias Ecuador, RSS)
# -----------------------------------------------------------------------------
# Script del autor (inicio_corpus_dci.R) con tres ajustes marcados [AJUSTE]: usa la tabla limpia, guarda todas las
# noticias únicas y una muestra de 100 por ventana anual (no las 500 más recientes), y guarda data/corpus_dci.rds.
# Necesita internet y el resultado cambia con la fecha: por eso el corpus usado se entrega en data/corpus_dci.rds.
# Se descarga solo si DESCARGAR_CORPUS es TRUE o si el archivo no existe.

DESCARGAR_CORPUS <- FALSE
if (DESCARGAR_CORPUS || !file.exists("data/corpus_dci.rds")) {
  suppressPackageStartupMessages({ library(xml2); library(lubridate) })
  invisible(Sys.setlocale("LC_TIME", "C"))
  dir.create("datos", showWarnings = FALSE)

  # 1. Función para buscar en Google Noticias RSS ---------------------------------------------------------------
  buscar_noticias <- function(tema, fecha_inicio = NULL, fecha_fin = NULL) {
    q <- tema
    if (!is.null(fecha_inicio)) q <- paste0(q, " after:", fecha_inicio)
    if (!is.null(fecha_fin))    q <- paste0(q, " before:", fecha_fin)
    url <- paste0("https://news.google.com/rss/search?q=", URLencode(q), "&hl=es-419&gl=EC&ceid=EC:es-419")
    vacio <- tibble(titulo = character(), fecha = character(), descripcion = character(), url = character())
    tryCatch({
      x <- read_xml(url); items <- xml_find_all(x, "//item")
      tibble(titulo = xml_text(xml_find_all(items, "./title")), fecha = xml_text(xml_find_all(items, "./pubDate")),
             descripcion = xml_text(xml_find_all(items, "./description")), url = xml_text(xml_find_all(items, "./link")))
    }, error = function(e) vacio)
  }

  # 2. Temas ------------------------------------------------------------------------------------------------------
  temas <- c('"desnutrición crónica infantil" Ecuador', '"desnutrición infantil" Ecuador', '"nutrición infantil" Ecuador',
             '"lactancia materna" Ecuador', '"alimentación infantil" Ecuador', '"anemia infantil" Ecuador',
             '"agua potable" niños Ecuador', '"saneamiento" niños Ecuador', '"seguridad alimentaria" Ecuador',
             '"salud materno infantil" Ecuador')

  # 3. Periodos (ventanas anuales) -----------------------------------------------------------------------------
  periodos <- tibble(inicio = c("2022-01-01", "2023-01-01", "2024-01-01", "2025-01-01", "2026-01-01"),
                     fin    = c("2023-01-01", "2024-01-01", "2025-01-01", "2026-01-01", "2027-01-01"))

  # 4-5. Combinaciones y búsquedas ---------------------------------------------------------------------------
  consultas <- expand_grid(tema = temas, periodo = seq_len(nrow(periodos))) |>
    mutate(inicio = periodos$inicio[periodo], fin = periodos$fin[periodo])
  noticias <- pmap_dfr(consultas, function(tema, periodo, inicio, fin) {
    cat("Buscando:", tema, "|", inicio, "-", fin, "\n"); Sys.sleep(1)
    buscar_noticias(tema, inicio, fin) |> mutate(consulta = tema, periodo = periodo)
  })

  # 6. Limpiar HTML de la descripción y convertir la fecha ([AJUSTE] se sigue con esta tabla) ----------------
  noticias_limpio <- noticias |>
    mutate(descripcion = descripcion |> str_remove_all("<[^>]+>") |> str_squish(), titulo = str_squish(titulo),
           fecha = as.Date(parse_date_time(str_remove(fecha, "^[A-Za-z]{3}, "), orders = "d b Y H:M:S", tz = "GMT")))

  # 7-9. Sin información, duplicados, orden ---------------------------------------------------------------------
  noticias <- noticias_limpio |>
    filter(!is.na(titulo), titulo != "", !is.na(descripcion), descripcion != "", !is.na(fecha)) |>
    distinct(titulo, .keep_all = TRUE) |> arrange(desc(fecha))
  cat("\nDocumentos encontrados:", nrow(noticias), "\n")

  # 11. Muestra de hasta 100 por ventana anual ([AJUSTE]) y guardado ---------------------------------------------
  corpus_500 <- noticias |> group_by(periodo) |> slice_sample(n = 100) |> ungroup() |> arrange(desc(fecha))
  print(count(noticias, periodo)); cat("Documentos en la muestra:", nrow(corpus_500), "\n")
  write.csv(noticias, "data/corpus_dci_completo.csv", row.names = FALSE, fileEncoding = "UTF-8")
  write.csv(corpus_500, "data/corpus_dci_500.csv", row.names = FALSE, fileEncoding = "UTF-8")
  saveRDS(noticias, "data/corpus_dci.rds")   # lo que usa el PASO 9 (todas las noticias únicas)
}


# -----------------------------------------------------------------------------
# PASO 9. Análisis de texto de las noticias e integración con el modelo y los perfiles
# -----------------------------------------------------------------------------
# Preprocesamiento en español, TF-IDF y bigramas por periodo, LDA (K por coherencia UMass y perplejidad), mapeo de tópicos a
# los dominios del modelo, brecha agenda-evidencia y visibilidad de cada perfil. Integración ecológica (sin vincular noticias
# con registros). Salida: salidas/texto.rds

suppressPackageStartupMessages({ library(tidytext); library(topicmodels); library(Matrix) })
set.seed(2026)

ruta_corpus <- Sys.getenv("CORPUS_RUTA", "data/corpus_dci.rds")
stopifnot("No se encontró el corpus: ver LEEME.txt" = file.exists(ruta_corpus))

# ------------------------------------------------------------------------------------------------
# 1. Lectura y depuración ------------------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
crudo <- if (grepl("\\.rds$", ruta_corpus, ignore.case = TRUE)) readRDS(ruta_corpus) else
  readr::read_delim(ruta_corpus, delim = if (grepl("\\.csv$", ruta_corpus)) "," else ";", show_col_types = FALSE)
crudo <- as_tibble(crudo)
min_palabras <- as.integer(Sys.getenv("MIN_PALABRAS", "6"))   # titulares de Google Noticias: textos cortos; con notas completas usar MIN_PALABRAS=40
# Nombres alternativos habituales -> esquema (id, fecha, medio, titulo, texto)
alias <- list(fecha = c("fecha", "date", "fecha_publicacion", "published", "fecha_pub"),
              medio = c("medio", "source", "fuente", "sitio", "dominio"),
              titulo = c("titulo", "título", "title", "titular", "headline"),
              texto = c("texto", "text", "contenido", "cuerpo", "body", "noticia", "content", "descripcion", "descripción", "resumen"))
for (nm in names(alias)) { hit <- intersect(alias[[nm]], names(crudo)); if (!nm %in% names(crudo) && length(hit)) crudo <- rename(crudo, !!nm := all_of(hit[1])) }
for (nm in c("medio", "titulo")) if (!nm %in% names(crudo)) crudo[[nm]] <- NA_character_
stopifnot(all(c("fecha", "texto") %in% names(crudo)))
if (!"id" %in% names(crudo)) crudo$id <- seq_len(nrow(crudo))
parse_fecha <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  x <- as.character(x); invisible(Sys.setlocale("LC_TIME", "C"))   # fechas RSS: "Tue, 24 Nov 2026 14:05:00 GMT"
  coalesce(as.Date(substr(x, 1, 10), "%Y-%m-%d"), as.Date(x, "%d/%m/%Y"), as.Date(str_remove(x, "^[A-Za-z]{3}, "), "%d %b %Y"))
}
crudo$fecha <- suppressWarnings(parse_fecha(crudo$fecha))

# Corpus de Google Noticias: el título termina en " - Medio" y la descripción es HTML que repite el título y el medio.
# Se quita el HTML, se extrae el medio del sufijo del título y no se duplica el título dentro del texto.
sin_html <- \(x) str_squish(str_replace_all(str_remove_all(coalesce(as.character(x), ""), "<[^>]+>"), "&[a-zA-Z]+;|&#[0-9]+;", " "))
corpus <- crudo |>
  mutate(titulo = sin_html(titulo), texto = sin_html(texto),
         medio = coalesce(as.character(medio), str_extract(titulo, "(?<= - )[^-]+$")),
         titulo = str_remove(titulo, " - [^-]+$"),
         texto = if_else(str_detect(texto, stringr::fixed(titulo)) & nchar(texto) < nchar(titulo) + 60, titulo, paste(titulo, texto))) |>
  transmute(id = as.character(id), fecha, medio, titulo, texto = str_squish(texto)) |>
  filter(!is.na(fecha), nchar(texto) > 0)
n_inicial <- nrow(crudo)
corpus <- corpus |> distinct(titulo, fecha, .keep_all = TRUE) |>             # duplicados exactos de la misma nota
  mutate(n_palabras = str_count(texto, "\\S+")) |> filter(n_palabras >= min_palabras) |> # notas demasiado cortas (avisos, pies de foto)
  mutate(periodo = asigna_periodo(fecha))
depuracion <- tibble(paso = c("Noticias en el archivo", paste0("Tras quitar duplicados, sin fecha y < ", min_palabras, " palabras")), n = c(n_inicial, nrow(corpus)))

# ------------------------------------------------------------------------------------------------
# 2. Preprocesamiento en español -----------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
limpiar <- function(x) x |> str_to_lower() |>
  str_replace_all("https?://\\S+|www\\.\\S+", " ") |> str_replace_all("\\S+@\\S+", " ") |>   # URL y correos
  str_replace_all("[0-9]+([.,][0-9]+)?", " ") |>                                          # cifras (se analizan aparte)
  str_replace_all("[^\\p{L}\\s]", " ") |> str_squish()                                    # puntuación y símbolos
# Stopwords: lista Snowball del español + vocabulario periodístico + términos de la CONSULTA (aparecen en todas
# las noticias por construcción del corpus y no discriminan temas)
sw_extra <- c("según", "dijo", "indicó", "señaló", "afirmó", "explicó", "añadió", "puede", "pueden", "hacer", "hacen", "además",
              "también", "así", "tras", "hacia", "través", "cada", "parte", "manera", "forma", "sobre", "entre", "año", "años", "mes", "meses",
              "día", "días", "ecuador", "ecuatoriano", "ecuatoriana", "ecuatorianos", "país", "quito", "guayaquil", "nacional", "ser", "hay", "ahora",
              "hoy", "ayer", "tiempo", "vez", "veces", "caso", "casos", "dos", "tres", "primero", "primera", "segundo", "nuevo", "nueva", "mismo",
              "solo", "sólo", "todos", "todas", "otros", "otras", "tener", "tiene", "tienen", "van", "será", "fue", "fueron", "está", "están",
              "cómo", "maría", "josé", "pinto", "daniel", "noboa", "vicepresidenta", "presidente", "presidenta", "informó", "entrevista", "foto", "redacción", "agencia", "público", "pública", "comercio", "universo", "primicias", "vistazo")
sw_consulta <- c("desnutrición", "desnutrido", "desnutridos", "crónica", "crónico", "infantil", "infantiles", "dci", "niño", "niña", "niños", "niñas")
sw <- unique(c(stopwords::stopwords("es"), sw_extra, sw_consulta, str_to_lower(na.omit(unique(corpus$medio)))))

corpus <- corpus |> mutate(limpio = limpiar(texto))
tokens <- corpus |> select(id, periodo, limpio) |> unnest_tokens(palabra, limpio) |>
  filter(!palabra %in% sw, nchar(palabra) >= 3) |>
  mutate(raiz = SnowballC::wordStem(palabra, language = "spanish"))
# forma de visualización: palabra más frecuente de cada raíz
forma <- tokens |> count(raiz, palabra) |> group_by(raiz) |> slice_max(n, n = 1, with_ties = FALSE) |> ungroup() |> select(raiz, forma = palabra)

# ------------------------------------------------------------------------------------------------
# 3. Exploración: frecuencias, bigramas y TF-IDF por periodo -----------------------------------------
# ------------------------------------------------------------------------------------------------
frec <- tokens |> count(raiz, name = "n") |> left_join(forma, by = "raiz") |> arrange(desc(n))
bigramas <- corpus |> select(id, periodo, limpio) |> unnest_tokens(bigrama, limpio, token = "ngrams", n = 2) |>
  separate(bigrama, c("p1", "p2"), sep = " ") |> filter(!p1 %in% sw, !p2 %in% sw, nchar(p1) >= 3, nchar(p2) >= 3) |>
  unite(bigrama, p1, p2, sep = " ")
bi_frec <- bigramas |> count(bigrama, name = "n") |> arrange(desc(n))
tfidf_periodo <- tokens |> filter(periodo %in% c("R1", "R2", "Entre R2 y R3", "R3")) |> count(periodo, raiz) |>
  bind_tf_idf(raiz, periodo, n) |> left_join(forma, by = "raiz") |> group_by(periodo) |> slice_max(tf_idf, n = 10, with_ties = FALSE) |> ungroup()
bi_tfidf_periodo <- bigramas |> filter(periodo %in% c("R1", "R2", "Entre R2 y R3", "R3")) |> count(periodo, bigrama) |>
  bind_tf_idf(bigrama, periodo, n) |> group_by(periodo) |> slice_max(tf_idf, n = 8, with_ties = FALSE) |> ungroup()


# ------------------------------------------------------------------------------------------------
# 3b. Sentimientos con el léxico NRC en español
# ------------------------------------------------------------------------------------------------
# Polaridad de cada nota = (palabras positivas - negativas) / palabras. Los titulares son muy cortos: se reporta por periodo y por tópico
# dominante como orientación. El léxico (traducido del inglés) no entiende negaciones ni ironía.
sentimiento <- NULL
if (requireNamespace("syuzhet", quietly = TRUE)) {
  nrc_es <- syuzhet::get_sentiment_dictionary("nrc", language = "spanish") |> as_tibble() |>
    transmute(palabra = str_to_lower(word), sentimiento = sentiment) |> distinct(palabra, sentimiento)
  polaridad <- tokens |> inner_join(filter(nrc_es, sentimiento %in% c("positive", "negative")), by = "palabra", relationship = "many-to-many") |>
    group_by(id) |> summarise(positivas = sum(sentimiento == "positive"), negativas = sum(sentimiento == "negative"), .groups = "drop") |>
    right_join(count(tokens, id, name = "total"), by = "id") |>
    mutate(across(c(positivas, negativas), \(x) replace_na(x, 0)), polaridad = (positivas - negativas) / total) |>
    left_join(corpus |> select(id, periodo), by = "id")
  sentimiento <- list(
    por_periodo = polaridad |> filter(periodo %in% c("R1", "R2", "Entre R2 y R3", "R3")) |> group_by(periodo) |>
      summarise(n = n(), polaridad_media = mean(polaridad), pct_negativas = mean(polaridad < 0), .groups = "drop"),
    n_docs = nrow(polaridad), polaridad_media = mean(polaridad$polaridad), pct_con_lexico = mean(polaridad$positivas + polaridad$negativas > 0))
}

# ------------------------------------------------------------------------------------------------
# 4. LDA: elección de K y modelo final -------------------------------------------------------------
# ------------------------------------------------------------------------------------------------
cuenta <- tokens |> count(id, raiz) |>
  group_by(raiz) |> filter(n() >= 5, n() <= 0.5 * n_distinct(corpus$id)) |> ungroup()       # raras y omnipresentes fuera
dtm <- cuenta |> cast_dtm(id, raiz, n)
min_tok <- as.integer(Sys.getenv("MIN_TOKENS", "3"))   # titulares: pocas palabras útiles por documento (con notas completas usar 15)
dtm <- dtm[slam::row_sums(dtm) >= min_tok, ]
message("DTM: ", nrow(dtm), " documentos x ", ncol(dtm), " términos")
bin <- sparseMatrix(i = dtm$i, j = dtm$j, x = 1, dims = dim(dtm), dimnames = dimnames(dtm))
df_term <- colSums(bin); co <- crossprod(bin)
coherencia <- function(mod, top = 10) mean(map_dbl(seq_len(mod@k), \(t) {
  w <- names(sort(posterior(mod)$terms[t, ], decreasing = TRUE))[seq_len(top)]
  s <- 0; for (i in 2:top) for (j in 1:(i - 1)) s <- s + log((co[w[i], w[j]] + 1) / df_term[w[j]]); s }))
set.seed(2026)
idx_te <- sample(nrow(dtm), round(0.2 * nrow(dtm)))
grid_k <- c(4, 6, 8, 10)
sel_k <- map_dfr(grid_k, \(k) {
  m <- LDA(dtm[-idx_te, ], k = k, method = "VEM", control = list(seed = 2026, alpha = 0.1, estimate.alpha = FALSE))   # titulares: pocos temas por documento (alfa bajo fijo)
  tibble(k = k, perplejidad = perplexity(m, dtm[idx_te, ]), coherencia = coherencia(m))
})
# Regla (parsimonia): K menor cuya coherencia media esté a menos del 5 % de la máxima (K <= 10 para poder interpretarlos con textos cortos)
k_lda <- sel_k |> filter(coherencia >= max(coherencia) - 0.05 * abs(max(coherencia))) |> slice_min(k, n = 1) |> pull(k)
lda <- LDA(dtm, k = k_lda, method = "VEM", control = list(seed = 2026, alpha = 0.1, estimate.alpha = FALSE))   # titulares: pocos temas por documento (alfa bajo fijo)
beta <- tidy(lda, matrix = "beta") |> rename(raiz = term) |> left_join(forma, by = "raiz")
gamma <- tidy(lda, matrix = "gamma") |> rename(id = document, tema = topic) |> left_join(corpus |> select(id, periodo, fecha, medio), by = "id")
top_terminos <- beta |> group_by(topic) |> slice_max(beta, n = 10, with_ties = FALSE) |> summarise(terminos = paste(forma, collapse = ", "), .groups = "drop") |> rename(tema = topic)
prev_tema <- gamma |> group_by(tema) |> summarise(prevalencia = mean(gamma), .groups = "drop")
prev_tema_periodo <- gamma |> filter(periodo %in% c("R1", "R2", "Entre R2 y R3", "R3")) |> group_by(periodo, tema) |> summarise(prevalencia = mean(gamma), n_docs = n(), .groups = "drop")

# Polaridad por tópico dominante (después de ajustar el LDA)
if (!is.null(sentimiento)) {
  dom_doc <- gamma |> group_by(id) |> slice_max(gamma, n = 1, with_ties = FALSE) |> ungroup() |> select(id, tema)
  sentimiento$por_tema <- polaridad |> inner_join(dom_doc, by = "id") |> group_by(tema) |>
    summarise(n = n(), polaridad_media = mean(polaridad), pct_negativas = mean(polaridad < 0), .groups = "drop")
}

# ------------------------------------------------------------------------------------------------
# 5. Integración con el análisis estructurado ----------------------------------------------------------
# ------------------------------------------------------------------------------------------------
# 5a. Léxico de dominios (mismos dominios que agrupan los predictores del modelo supervisado)
lexico <- list(
  "Lactancia y alimentación" = c("lactancia", "leche", "materna", "amamantar", "alimentación", "alimentos", "complementaria", "nutrición", "nutricional", "dieta", "papilla", "comer"),
  "Control prenatal y micronutrientes" = c("embarazo", "embarazada", "embarazadas", "gestante", "gestantes", "prenatal", "controles", "hierro", "fólico", "micronutrientes", "vitaminas", "suplementación", "anemia", "sulfato"),
  "Parto y recién nacido" = c("parto", "nacimiento", "recién", "nacido", "nacidos", "prematuro", "prematuros", "neonatal", "maternidad", "cesárea", "bebé", "bebés", "natalidad"),
  "Salud infantil, vacunas y suplementos" = c("vacuna", "vacunas", "vacunación", "salud", "médico", "médicos", "hospital", "diarrea", "enfermedad", "enfermedades", "infecciones", "desparasitación", "pediatra", "centros"),
  "Agua, saneamiento e higiene" = c("agua", "potable", "saneamiento", "alcantarillado", "higiene", "lavado", "manos", "letrina", "baño", "entubada", "contaminada", "cloro"),
  "Pobreza y programas sociales" = c("pobreza", "bono", "bonos", "programa", "programas", "social", "sociales", "estrategia", "política", "políticas", "presupuesto", "ministerio", "inclusión", "plan", "gobierno", "inversión", "millones", "infancia", "futuro"),
  "Inseguridad alimentaria" = c("hambre", "seguridad", "inseguridad", "canasta", "precios", "crisis", "alimentaria", "soberanía", "agricultura", "producción", "cosecha"),
  "Vivienda" = c("vivienda", "viviendas", "casa", "casas", "hogar", "hogares", "hacinamiento", "techo", "piso"),
  "Madre y composición del hogar" = c("madre", "madres", "mujeres", "mujer", "familia", "familias", "adolescentes", "educación", "padres", "cuidadores", "escolaridad"),
  "Territorio" = c("provincia", "provincias", "rural", "rurales", "comunidad", "comunidades", "indígena", "indígenas", "amazonía", "sierra", "costa", "parroquia", "parroquias", "cantón", "chimborazo", "cotopaxi", "bolívar", "territorio", "zonas", "altura"),
  "Niño: edad y sexo" = c("mil", "primeros", "menores", "niñez", "edad", "crecimiento", "talla", "desarrollo", "lactantes"))
lex_tab <- imap_dfr(lexico, \(p, d) tibble(dominio = d, palabra = p, raiz = SnowballC::wordStem(p, language = "spanish"))) |>
  group_by(raiz) |> filter(n_distinct(dominio) == 1) |> ungroup() |> distinct(dominio, raiz)   # una raíz, un dominio

# Afinidad tema-dominio: masa de probabilidad del tema sobre las raíces del léxico del dominio
afinidad <- beta |> inner_join(lex_tab, by = "raiz", relationship = "many-to-many") |> group_by(tema = topic, dominio) |>
  summarise(afinidad = sum(beta), .groups = "drop")
mapa_auto <- afinidad |> group_by(tema) |> slice_max(afinidad, n = 1, with_ties = FALSE) |> ungroup() |>
  mutate(dominio = if_else(afinidad >= 0.02, dominio, "Sin dominio (general)"))
mapa_auto <- tibble(tema = seq_len(k_lda)) |> left_join(mapa_auto, by = "tema") |> mutate(dominio = coalesce(dominio, "Sin dominio (general)"))
# Revisión manual opcional: data/mapa_topicos_dominios.csv con columnas tema,dominio (sustituye a la asignación automática)
mapa <- if (file.exists("data/mapa_topicos_dominios.csv")) readr::read_csv("data/mapa_topicos_dominios.csv", show_col_types = FALSE) |> select(tema, dominio) |>
  right_join(select(mapa_auto, tema), by = "tema") |> left_join(select(mapa_auto, tema, auto = dominio), by = "tema") |> transmute(tema, dominio = coalesce(dominio, auto)) else select(mapa_auto, tema, dominio)

dir.create("salidas", showWarnings = FALSE)
mapa_auto |> left_join(top_terminos, by = "tema") |> left_join(prev_tema, by = "tema") |> mutate(dominio_revisado = dominio) |>
  readr::write_csv("salidas/mapa_topicos_dominios_para_revisar.csv")   # copiar a data/mapa_topicos_dominios.csv tras revisarlo
atencion <- function(g) g |> left_join(mapa, by = "tema") |> group_by(dominio) |> summarise(atencion = sum(gamma), .groups = "drop") |> mutate(atencion = atencion / sum(atencion))   # incluye "Sin dominio (general)"
pct_sin_dominio <- atencion(gamma) |> filter(dominio == "Sin dominio (general)") |> pull(atencion) |> (\(x) if (length(x)) x else 0)()
atencion_total <- atencion(gamma)
atencion_periodo <- gamma |> filter(periodo %in% c("R1", "R2", "Entre R2 y R3", "R3")) |> group_split(periodo) |>
  map_dfr(\(g) atencion(g) |> mutate(periodo = as.character(g$periodo[1])))
# Robustez: atención medida directamente con el léxico (fracción de términos del corpus que pertenecen al dominio)
atencion_lex <- tokens |> inner_join(lex_tab, by = "raiz", relationship = "many-to-many") |> count(dominio) |> mutate(atencion_lex = n / sum(n)) |> select(dominio, atencion_lex)

# 5b. Brecha entre atención mediática y peso predictivo (dominios del modelo supervisado)
mod <- readRDS("salidas/modelos.rds")
peso <- mod$imp_dom |> transmute(dominio, imp = pmax(caida_auc, 0), peso_modelo = imp / sum(imp))
atencion_dom <- atencion_total |> filter(dominio != "Sin dominio (general)") |> mutate(atencion = atencion / sum(atencion))   # renormalizada sobre los 11 dominios
brecha <- peso |> left_join(atencion_dom |> rename(atencion_prensa = atencion), by = "dominio") |>
  left_join(atencion_lex, by = "dominio") |>
  mutate(across(c(atencion_prensa, atencion_lex), \(x) coalesce(x, 0)), brecha = peso_modelo - atencion_prensa,
         rango_modelo = rank(-peso_modelo), rango_prensa = rank(-atencion_prensa)) |> arrange(desc(brecha))
corr_brecha <- tibble(spearman_lda = suppressWarnings(cor(brecha$peso_modelo, brecha$atencion_prensa, method = "spearman")),
                      spearman_lexico = suppressWarnings(cor(brecha$peso_modelo, brecha$atencion_lex, method = "spearman")),
                      spearman_lda_lexico = suppressWarnings(cor(brecha$atencion_prensa, brecha$atencion_lex, method = "spearman")), n_dominios = nrow(brecha))

# 5c. Visibilidad mediática de los perfiles (similitud coseno TF-IDF entre el "perfil escrito" y cada noticia)
frases <- tibble::tribble(
  ~variable, ~nivel, ~texto,
  "area", "Rural", "rural comunidad campo campesino zonas rurales", "area", "Urbana", "urbana ciudad urbano",
  "region", "Sierra", "sierra altura andina páramo", "region", "Costa", "costa litoral", "region", "Amazonía", "amazonía amazónica selva",
  "altitud_m", "+", "sierra altura andina páramo montaña", "altitud_m", "-", "costa litoral calor",
  "quintil_n", "+", "ingresos altos clase media", "quintil_n", "-", "pobreza ingresos bajos pobres",
  "pobreza_nbi", "Pobre", "pobreza necesidades básicas insatisfechas pobres", "pobreza_nbi", "No pobre", "hogares sin pobreza",
  "saneamiento", "Alcantarillado", "alcantarillado servicios básicos", "saneamiento", "Pozo séptico/biodigestor", "pozo séptico saneamiento",
  "saneamiento", "Pozo ciego", "pozo ciego saneamiento", "saneamiento", "Letrina/descarga directa/sin servicio", "letrina saneamiento baño sin servicio higiénico",
  "agua_vivienda", "Tubería dentro de la vivienda", "agua potable entubada servicio", "agua_vivienda", "Tubería fuera, dentro del lote", "agua entubada",
  "agua_vivienda", "Fuera del lote o sin tubería", "agua contaminada sin agua río pozo",
  "piso", "Adecuado", "vivienda adecuada", "piso", "Precario (tabla/caña/tierra/otro)", "vivienda precaria piso de tierra casa de caña",
  "hacinamiento", "+", "hacinamiento familias numerosas vivienda", "hacinamiento", "-", "vivienda amplia",
  "inseg_alimentaria", "Sin inseguridad", "alimentos suficientes", "inseg_alimentaria", "Leve (1-3 ítems)", "inseguridad alimentaria",
  "inseg_alimentaria", "Moderada/severa (4+ ítems)", "hambre inseguridad alimentaria canasta básica",
  "madre_instr", "Básica o ninguna", "madres educación básica analfabetismo escolaridad", "madre_instr", "Media/Bachillerato", "madres bachillerato educación",
  "madre_instr", "Superior", "madres educación superior", "madre_adolescente", "Sí", "embarazo adolescente madres adolescentes", "madre_adolescente", "No", "madres adultas",
  "n_ctrl_prenatales", "+", "controles prenatales atención prenatal embarazadas", "n_ctrl_prenatales", "-", "sin controles prenatales embarazadas",
  "parto_atendido", "Partera/familiar/otro", "parto domiciliario partera", "parto_atendido", "Personal de salud", "parto hospital atención médica",
  "hogar_bdh", "Sí", "bono de desarrollo humano transferencias bono programa social", "hogar_bdh", "No", "hogares sin bono",
  "cocina_combustible", "Leña/carbón", "leña cocina humo", "cocina_combustible", "Gas/electricidad", "gas electricidad cocina",
  "cocina_combustible", "Otro/no cocina", "cocina combustible", "internet", "Sí", "internet conectividad", "internet", "No", "sin internet conectividad")
cl <- readRDS("salidas/cluster.rds")
consulta <- cl$descr |> mutate(signo = if_else(efecto > 0, "+", "-"),
                               nivel_j = if_else(nivel == "media", signo, nivel)) |>
  filter(efecto > 0 | nivel == "media") |> inner_join(frases, by = c("variable", "nivel_j" = "nivel")) |>
  group_by(perfil) |> slice_max(abs(efecto), n = 6, with_ties = FALSE) |> ungroup()
q_perfil <- consulta |> group_by(perfil) |> summarise(consulta = paste(texto, collapse = " "), .groups = "drop")

vocab <- colnames(dtm)
tf_doc <- cuenta |> mutate(id = as.character(id)) |> filter(raiz %in% vocab, id %in% rownames(dtm)) |> bind_tf_idf(raiz, id, n)
M <- sparseMatrix(i = match(tf_doc$id, rownames(dtm)), j = match(tf_doc$raiz, vocab), x = tf_doc$tf_idf,
                  dims = dim(dtm), dimnames = dimnames(dtm))
idf <- tf_doc |> distinct(raiz, idf) |> deframe(); idf <- idf[vocab]; idf[is.na(idf)] <- 0
vec_q <- map(q_perfil$consulta, \(q) { r <- tibble(palabra = unlist(str_split(limpiar(q), " "))) |> filter(!palabra %in% sw) |>
  mutate(raiz = SnowballC::wordStem(palabra, language = "spanish")) |> count(raiz)
  v <- numeric(length(vocab)); names(v) <- vocab; m <- r |> filter(raiz %in% vocab); v[m$raiz] <- m$n * idf[m$raiz]; v })
norma <- sqrt(rowSums(M^2)); norma[norma == 0] <- 1
sim <- sapply(vec_q, \(v) as.numeric(M %*% v) / (norma * max(sqrt(sum(v^2)), 1e-9)))
colnames(sim) <- paste0("perfil_", q_perfil$perfil)
asign_doc <- tibble(id = rownames(dtm), max_sim = apply(sim, 1, max), perfil = q_perfil$perfil[max.col(sim, ties.method = "first")]) |>
  mutate(cerca = max_sim >= quantile(max_sim, 0.5, na.rm = TRUE)) |>      # noticias con afinidad por encima de la mediana
  left_join(corpus |> select(id, periodo), by = "id")
visibilidad <- asign_doc |> filter(cerca) |> count(perfil, name = "n_noticias") |> mutate(pct_noticias = n_noticias / sum(n_noticias)) |>
  left_join(cl$dci_perfil |> mutate(carga_dci = prev_dci * n / sum(prev_dci * n)) |> select(perfil, pct_ninos, prev_dci, carga_dci), by = "perfil") |>
  mutate(razon_visibilidad_carga = pct_noticias / carga_dci) |> arrange(desc(prev_dci))
sim_media_perfil <- tibble(perfil = q_perfil$perfil, sim_media = colMeans(sim), sim_p90 = apply(sim, 2, quantile, 0.9))

texto <- list(ruta = ruta_corpus, depuracion = depuracion, n_docs = nrow(corpus), n_tokens = nrow(tokens), n_terminos = ncol(dtm), n_docs_dtm = nrow(dtm),
  por_periodo = count(corpus, periodo), por_medio = count(corpus, medio, sort = TRUE), rango_fechas = range(corpus$fecha), mediana_palabras = median(corpus$n_palabras),
  frec = head(frec, 30), bi_frec = head(bi_frec, 20), tfidf_periodo = tfidf_periodo, bi_tfidf_periodo = bi_tfidf_periodo,
  sel_k = sel_k, k_lda = k_lda, top_terminos = top_terminos, prev_tema = prev_tema, prev_tema_periodo = prev_tema_periodo,
  mapa = mapa, pct_sin_dominio = pct_sin_dominio, afinidad = afinidad, atencion_total = atencion_total, atencion_periodo = atencion_periodo, atencion_lex = atencion_lex,
  brecha = brecha, corr_brecha = corr_brecha, q_perfil = q_perfil, visibilidad = visibilidad, sim_media_perfil = sim_media_perfil,
  sw_consulta = sw_consulta, n_sw = length(sw), sentimiento = sentimiento)
saveRDS(texto, "salidas/texto.rds")
message("Corpus: ", nrow(corpus), " noticias; K = ", k_lda); print(sel_k); print(mapa |> left_join(top_terminos, by = "tema")); print(brecha); print(visibilidad)



# =============================================================================
#  FIGURAS
# =============================================================================


# -----------------------------------------------------------------------------
# PASO 10. Figuras
# -----------------------------------------------------------------------------
# Salidas: figuras/*.png

suppressPackageStartupMessages({library(tidyverse); library(yardstick); library(patchwork)})
azul <- "#1856A1"; marino <- "#1F1E3E"; celeste <- "#7FA6D6"; naranja <- "#E07B39"
tema <- theme_minimal(base_size = 16) + theme(plot.title = element_text(colour = marino, face = "bold"), panel.grid.minor = element_blank())
dir.create("figuras", showWarnings = FALSE)
base <- readRDS("salidas/base_analitica.rds"); mod <- readRDS("salidas/modelos.rds"); cl <- readRDS("salidas/cluster.rds")
hay_texto <- file.exists("salidas/texto.rds"); tx <- if (hay_texto) readRDS("salidas/texto.rds")
best <- mod$orden[1]; pf <- \(x, d = 1) formatC(100 * x, format = "f", digits = d, decimal.mark = ",")
g <- \(png, p, w = 8, h = 4.6) guardar(p, png, w, h)

prev <- base |> group_by(ronda) |> summarise(prev = weighted.mean(dci, fexp), n = n())
g("p_prev.png", ggplot(prev, aes(ronda, prev)) + geom_col(fill = azul, width = .6) + geom_text(aes(label = paste0(pf(prev), " %")), vjust = -.4, size = 6) +
  scale_y_continuous(labels = scales::label_percent(), limits = c(0, .24)) + labs(x = NULL, y = NULL, title = "Prevalencia de DCI por ronda") + tema, 6, 4.4)

pp <- mod$pred_prueba |> filter(modelo == best)
g("p_roc_pr.png", (ggplot(roc_curve(pp, dci_f, .pred_dci), aes(1 - specificity, sensitivity)) + geom_line(colour = azul, linewidth = 1.3) + geom_abline(linetype = 2, colour = "grey50") + labs(x = "1 - especificidad", y = "Sensibilidad", title = "ROC en R3") + tema) |
  (ggplot(pr_curve(pp, dci_f, .pred_dci), aes(recall, precision)) + geom_line(colour = naranja, linewidth = 1.3) + geom_hline(yintercept = mod$prev$prueba, linetype = 2, colour = "grey50") + labs(x = "Recall", y = "Precisión", title = "Precisión-recall en R3") + tema), 11, 4.6)

g("p_temporal.png", mod$comparacion |> mutate(e = c("Aleatoria\n(R1+R2)", "R1 → R2", "R1+R2 → R3", "R3, UPM\nno vistas")) |>
  ggplot(aes(factor(e, levels = e), roc_auc)) + geom_col(fill = c(celeste, celeste, azul, azul), width = .6) + geom_text(aes(label = round(roc_auc, 2)), vjust = -.4, size = 6) +
  coord_cartesian(ylim = c(.5, .78)) + labs(x = NULL, y = "AUC-ROC", title = "Validación temporal vs aleatoria") + tema, 8, 4.6)

g("p_dominios.png", mod$imp_dom |> ggplot(aes(caida_auc, reorder(dominio, caida_auc))) + geom_col(fill = azul) + labs(x = "Caída del AUC al permutar el dominio", y = NULL, title = "Importancia por dominio") + tema, 10, 4.8)

dp <- cl$dci_perfil |> arrange(desc(prev_dci)) |> mutate(letra = LETTERS[row_number()], carga = prev_dci * n / sum(prev_dci * n))
g("p_perfiles.png", dp |> select(letra, `R1+R2` = prev_dci_r12, R3 = prev_dci_r3) |> pivot_longer(-letra) |>
  ggplot(aes(letra, value, fill = name)) + geom_col(position = "dodge") + scale_fill_manual(values = c(azul, naranja)) +
  scale_y_continuous(labels = scales::label_percent()) + labs(x = "Perfil", y = "DCI", fill = NULL, title = "DCI por perfil (R3 no los definió)") + tema + theme(legend.position = "bottom"), 8, 4.6)

if (hay_texto) g("p_brecha.png", ggplot(tx$brecha, aes(atencion_prensa, peso_modelo, label = dominio)) + geom_abline(linetype = 2, colour = "grey60") + geom_point(size = 4, colour = azul) +
  ggrepel::geom_text_repel(size = 4.5, colour = marino) + scale_x_continuous(labels = scales::label_percent()) + scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "Atención de la prensa", y = "Peso en el modelo", title = "Agenda mediática vs evidencia") + tema, 9, 5)

# ---- Preparación de los datos ----
pr <- readRDS("salidas/preparacion.rds")
g("t1_faltantes.png", pr$faltantes |> slice_max(pct_faltante, n = 15) |>
  ggplot(aes(pct_faltante, reorder(variable, pct_faltante))) + geom_col(fill = azul) + scale_x_continuous(labels = scales::label_percent()) +
  labs(x = "Faltantes", y = NULL, title = "Variables con más datos faltantes") + tema, 8, 5)
g("t1_atipicos.png", pr$atipicos |> ggplot(aes(pct_tukey, reorder(variable, pct_tukey))) + geom_col(fill = celeste) + scale_x_continuous(labels = scales::label_percent()) +
  labs(x = "Valores fuera de los límites de Tukey", y = NULL, title = "Atípicos por variable numérica") + tema, 8, 4)
g("t1_auc_univariante.png", pr$asoc_num |> slice_max(abs(auc - .5), n = 12) |> ggplot(aes(auc, reorder(variable, auc))) + geom_col(fill = azul) +
  geom_vline(xintercept = .5, linetype = 2, colour = "grey50") + labs(x = "AUC univariante", y = NULL, title = "Asociación de cada variable numérica con la DCI") + tema, 8, 5)
g("t1_cramer.png", pr$asoc_cat |> slice_max(v_cramer, n = 12) |> ggplot(aes(v_cramer, reorder(variable, v_cramer))) + geom_col(fill = azul) +
  labs(x = "V de Cramér", y = NULL, title = "Asociación de cada variable categórica con la DCI") + tema, 8, 5)

# ---- Clasificación ----
g("t2_modelos_base.png", mod$base_modelos |> ggplot(aes(pr_auc, reorder(modelo, pr_auc))) + geom_col(fill = azul) + geom_vline(xintercept = mod$base_modelos$prevalencia[1], linetype = 2, colour = "grey50") +
  geom_text(aes(label = round(pr_auc, 3)), hjust = -.1, size = 5) + scale_x_continuous(expand = expansion(mult = c(0, .15))) +
  labs(x = "AUC-PR en validación (línea: prevalencia)", y = NULL, title = "Comparación inicial de clasificadores") + tema, 8, 4.4)
g("t2_desbalance.png", mod$desbalance |> select(estrategia, recall, precision, f2) |> pivot_longer(-estrategia) |>
  ggplot(aes(estrategia, value, fill = name)) + geom_col(position = "dodge") + scale_fill_manual(values = c(azul, naranja, celeste)) + coord_flip() +
  labs(x = NULL, y = NULL, fill = NULL, title = "Desbalance: remuestreo frente a umbral") + tema + theme(legend.position = "bottom"), 9, 4.8)
g("t2_cv.png", mod$cv_tabla |> ggplot(aes(mean_pr_auc, reorder(modelo, mean_pr_auc))) + geom_col(fill = azul, width = .6) +
  geom_errorbarh(aes(xmin = mean_pr_auc - std_err_pr_auc, xmax = mean_pr_auc + std_err_pr_auc), height = .2) +
  labs(x = "AUC-PR (validación cruzada por UPM)", y = NULL, title = "Modelos ajustados: validación cruzada") + tema, 8, 4)
g("t2_umbral.png", mod$curva_umbral |> select(umbral, recall, precision, f1, f2) |> pivot_longer(-umbral) |>
  ggplot(aes(umbral, value, colour = name)) + geom_line(linewidth = 1.1) + scale_colour_manual(values = c(azul, naranja, celeste, marino)) +
  labs(x = "Umbral de probabilidad", y = NULL, colour = NULL, title = "Elección del umbral con predicciones fuera de muestra") + tema + theme(legend.position = "bottom"), 8, 4.6)
g("t2_calibracion.png", mod$calibracion |> ggplot(aes(riesgo_medio, dci_observada)) + geom_abline(linetype = 2, colour = "grey50") + geom_line(colour = azul) + geom_point(size = 3, colour = azul) +
  scale_x_continuous(labels = scales::label_percent()) + scale_y_continuous(labels = scales::label_percent()) +
  labs(x = "Riesgo predicho (media por decil)", y = "DCI observada", title = "Calibración en R3") + tema, 6.5, 5)
g("t2_subgrupos.png", mod$subgrupos |> filter(n >= 100) |> mutate(grupo = paste0(variable, ": ", nivel)) |>
  ggplot(aes(roc_auc, reorder(grupo, roc_auc))) + geom_col(fill = azul) + coord_cartesian(xlim = c(.5, .8)) +
  labs(x = "AUC-ROC en R3", y = NULL, title = "Desempeño por subgrupos") + tema, 9, 5.5)
g("t2_importancia_variables.png", mod$imp_var |> slice_max(caida_auc, n = 15) |> ggplot(aes(caida_auc, reorder(nombre, caida_auc))) + geom_col(fill = azul) +
  geom_errorbarh(aes(xmin = caida_auc - ee, xmax = caida_auc + ee), height = .2) +
  labs(x = "Caída del AUC al permutar la variable", y = NULL, title = "Variables más importantes") + tema, 8, 5.5)

# ---- Agrupamiento ----
g("t3_eleccion_k.png", cl$tab_k |> select(k, `Silueta PAM` = sil_pam, `Silueta Ward` = sil_ward) |> pivot_longer(-k) |>
  ggplot(aes(k, value, colour = name)) + geom_line(linewidth = 1.1) + geom_point(size = 3) + scale_colour_manual(values = c(azul, naranja)) +
  labs(x = "Número de grupos (k)", y = "Silueta media", colour = NULL, title = "Elección de k") + tema + theme(legend.position = "bottom"), 7, 4.4)
g("t3_gap.png", cl$tab_k |> ggplot(aes(k, gap)) + geom_line(colour = azul, linewidth = 1.1) + geom_point(size = 3, colour = azul) +
  geom_errorbar(aes(ymin = gap - ee_gap, ymax = gap + ee_gap), width = .15, colour = azul) +
  labs(x = "Número de grupos (k)", y = "Estadístico gap", title = "Estadístico gap") + tema, 7, 4.4)
g("t3_estabilidad.png", cl$estab |> ggplot(aes(factor(grupo), jaccard_medio)) + geom_col(fill = azul, width = .6) + geom_hline(yintercept = .75, linetype = 2, colour = "grey50") +
  coord_cartesian(ylim = c(0, 1)) + labs(x = "Perfil", y = "Jaccard medio (bootstrap)", title = "Estabilidad de los perfiles") + tema, 6.5, 4.4)
g("t3_territorio.png", cl$territorio |> slice_max(prev_dci, n = 15) |> ggplot(aes(prev_dci, reorder(provincia, prev_dci))) + geom_col(fill = azul) +
  scale_x_continuous(labels = scales::label_percent()) + labs(x = "DCI", y = NULL, title = "Provincias con mayor DCI") + tema, 8, 5)

# ---- Texto ----
if (hay_texto) {
  g("t4_tfidf.png", tx$tfidf_periodo |> group_by(periodo) |> slice_max(tf_idf, n = 6, with_ties = FALSE) |> ungroup() |>
    ggplot(aes(tf_idf, reorder(paste(periodo, forma), tf_idf))) + geom_col(fill = azul) + facet_wrap(~ periodo, scales = "free_y") +
    labs(x = "TF-IDF", y = NULL, title = "Términos distintivos por periodo") + tema + theme(axis.text.y = element_text(size = 9)), 11, 7)
  g("t4_lda_k.png", tx$sel_k |> select(k, coherencia, perplejidad) |> pivot_longer(-k) |> ggplot(aes(k, value)) + geom_line(colour = azul, linewidth = 1.1) + geom_point(size = 3, colour = azul) +
    facet_wrap(~ name, scales = "free_y") + labs(x = "Número de temas (K)", y = NULL, title = "Elección de K en el LDA") + tema, 9, 4)
  g("t4_temas.png", tx$prev_tema |> ggplot(aes(prevalencia, reorder(tema, prevalencia))) + geom_col(fill = azul) + scale_x_continuous(labels = scales::label_percent()) +
    labs(x = "Prevalencia en el corpus", y = NULL, title = "Temas del corpus") + tema, 8, 4)
  g("t4_sentimiento_periodo.png", tx$sentimiento$por_periodo |> ggplot(aes(periodo, polaridad_media)) + geom_col(fill = azul) + geom_hline(yintercept = 0, colour = "grey40") +
    labs(x = NULL, y = "Polaridad media (NRC)", title = "Sentimiento de los titulares por periodo") + tema + theme(axis.text.x = element_text(angle = 25, hjust = 1)), 9, 4.4)
  g("t4_sentimiento_tema.png", tx$sentimiento$por_tema |> ggplot(aes(polaridad_media, reorder(tema, polaridad_media))) + geom_col(fill = azul) + geom_vline(xintercept = 0, colour = "grey40") +
    labs(x = "Polaridad media (NRC)", y = NULL, title = "Sentimiento por tema") + tema, 8, 4)
  g("t4_visibilidad.png", tx$visibilidad |> ggplot(aes(factor(perfil), razon_visibilidad_carga)) + geom_col(fill = azul, width = .6) + geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
    labs(x = "Perfil", y = "Visibilidad / carga de DCI", title = "Visibilidad mediática de cada perfil") + tema, 7, 4.4)
}

sessionInfo()
