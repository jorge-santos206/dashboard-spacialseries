# SAR Anomaly Analyzer — dashboard Shiny

Estrutura inicial do dashboard para o projeto de análise de imagens SAR com 2D-RARMA e GΓ-ARMA.

## 1. Estrutura

```text
SAR_Anomaly_Dashboard/
├── app.R
├── global.R
├── README.md
├── R/
│   └── helpers.R
├── modules/
│   ├── mod_overview.R
│   ├── mod_regions.R
│   ├── mod_modeling.R
│   ├── mod_detection.R
│   └── mod_diagnostics.R
└── www/
    └── styles.css
    └── sentinel1_overview.png
```

## 2. Dependências

No R:

```r
install.packages(c(
  "shiny", "shinydashboard", "shinyWidgets",
  "ggplot2", "DT", "terra"
))
```

Execute `app.R` no RStudio ou com:

```r
shiny::runApp()
```

## 3. Convenção das coordenadas

As coordenadas são índices de pixel da imagem original:
- `xmin`: primeira coluna;
- `xmax`: última coluna;
- `ymin`: primeira linha;
- `ymax`: última linha.

A origem é o canto superior esquerdo. A interface converte essas coordenadas para a pré-visualização reduzida. Os retângulos são desenhados sobre a imagem de pré-visualização.


