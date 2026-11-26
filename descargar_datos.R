# descargar_datos.R
# Descarga las bases completas de la ENDI (rondas 1, 2 y 3; cobertura nacional) en formato .rds desde el INEC y
# las deja en data/BDD_ENDI_R1_rds, R2 y R3, que son las rutas que usa proyecto_integrador.R (rutas_completas).
# Fuente: https://www.ecuadorencifras.gob.ec/encuesta-nacional-sobre-desnutricion-infantil/
# Licencia de los datos: Creative Commons Atribución 4.0 Internacional (INEC).
# Uso:  Rscript descargar_datos.R      (después: Rscript proyecto_integrador.R)
# Si el INEC cambia las direcciones, descargue a mano los .zip "Base datos RDS" de cada ronda en la página
# indicada y descomprímalos en data/BDD_ENDI_R1_rds, R2 y R3.

urls <- c(R1 = "https://www.ecuadorencifras.gob.ec/documentos/web-inec/ENDI/BDD_ENDI_R1_rds.zip",
          R2 = "https://www.ecuadorencifras.gob.ec/documentos/web-inec/ENDI/R2/BDD_ENDI_R2_rds.zip",
          R3 = "https://www.ecuadorencifras.gob.ec/documentos/web-inec/ENDI/R3/BDD_ENDI_R3_rds.zip")
bases <- c("f1_personas", "f1_hogar", "f2_mef", "f2_lactancia", "f2_salud_ninez")
options(timeout = 1800)

for (r in names(urls)) {
  destino <- file.path("data", paste0("BDD_ENDI_", r, "_rds"))
  dir.create(destino, recursive = TRUE, showWarnings = FALSE)
  esperados <- file.path(destino, paste0("BDD_ENDI_", r, "_", bases, ".rds"))
  if (all(file.exists(esperados))) { message(r, ": ya está completa, se omite."); next }
  zip <- file.path(destino, basename(urls[[r]]))
  if (!file.exists(zip)) { message("Descargando ", r, " ..."); download.file(urls[[r]], zip, mode = "wb") }
  unzip(zip, exdir = destino, junkpaths = TRUE)          # junkpaths: sin subcarpetas dentro del zip
  faltan <- esperados[!file.exists(esperados)]
  if (length(faltan) > 0)
    stop(r, ": faltan estos archivos tras descomprimir (revise los nombres en ", destino, "):\n  ", paste(basename(faltan), collapse = "\n  "))
}
message("Listo. Bases en data/BDD_ENDI_R*_rds/. Ejecute: Rscript proyecto_integrador.R")
