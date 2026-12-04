# Packages needed by the build but never loaded by project code, declared here so renv::snapshot() records them.
# downlit and xml2: Quarto's `code-link: true` (_quarto.yml) links function names in code chunks.
library(downlit)
library(xml2)
