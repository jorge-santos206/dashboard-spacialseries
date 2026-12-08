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

## 3. O que já está implementado

- Navegação com cinco páginas.
- Upload de um GeoTIFF de uma banda.
- Leitura única da imagem e geração de pré-visualização reduzida.
- Coordenadas de referência e de teste em pixels da imagem original.
- Retângulo verde para a região de referência e vermelho para a área de teste.
- Campos de parâmetros para 2D-RARMA e GΓ-ARMA.
- Painel de resultados da detecção.
- Espaços para resíduos, histograma, Q-Q, ACF e tabela de diagnósticos.

## 4. Convenção das coordenadas

As coordenadas são índices de pixel da imagem original:
- `xmin`: primeira coluna;
- `xmax`: última coluna;
- `ymin`: primeira linha;
- `ymax`: última linha.

A origem é o canto superior esquerdo. A interface converte essas coordenadas para a pré-visualização reduzida. Os retângulos são desenhados sobre a imagem de pré-visualização.

**Atenção:** esta primeira versão trabalha com coordenadas de pixel, não coordenadas geográficas (longitude/latitude). A conversão para coordenadas espaciais pode ser adicionada depois.

## 5. Onde integrar o código dos modelos

### Ajuste

Abra `modules/mod_modeling.R` e procure:

`PONTO DE INTEGRAÇÃO 1 — AJUSTE DO MODELO`

Nesse trecho:
1. Leia/corte a região de referência a partir de `image_state$path`.
2. Converta o recorte para a estrutura que suas funções esperam.
3. Chame a função de ajuste correspondente.
4. Guarde o objeto ajustado em `model_state$fit`.
5. Guarde resíduos e resultados de diagnóstico em `model_state$diagnostics`.

Estrutura sugerida para diagnósticos:

```r
model_state$diagnostics <- list(
  residuals = residuos,
  table = data.frame(
    Teste = c("Ljung-Box", "Outro teste"),
    Estatistica = c(NA, NA),
    p_valor = c(NA, NA)
  )
)
```

A estrutura é apenas um contrato sugerido; adapte aos objetos que suas funções realmente retornam.

### Detecção

Em `modules/mod_detection.R`, procure:

`PONTO DE INTEGRAÇÃO 2 — APLICAÇÃO DO MODELO E CLASSIFICAÇÃO`

A rotina deverá aplicar o modelo à região de teste e preencher:

```r
model_state$detection <- list(
  map = mapa_de_classificacao,
  n_anom = numero_de_pixels,
  pct = percentual_de_pixels
)
```

O campo `map` deve ser um objeto que possa ser plotado pelo método `plot()` ou substitua o bloco de visualização por `image()`/`ggplot()` conforme o formato produzido.

## 6. Observações de desempenho

- A imagem é lida uma vez por upload e mantida no estado reativo compartilhado.
- A pré-visualização é agregada para ter no máximo cerca de 1200 pixels no maior lado.
- O processamento estatístico deve usar somente os recortes de referência e teste.
- Os botões de execução evitam ajustar modelos a cada alteração de campo.
- Evite guardar cópias integrais da imagem em cada módulo.

## 7. Limitações conhecidas desta versão

- O código dos modelos ainda não está conectado.
- A detecção ainda não está conectada.
- O mapa de detecção e os gráficos são espaços reservados até a integração.
- A interface aceita GeoTIFF de uma banda; a interpretação radiométrica e eventuais transformações devem ser definidas conforme o pipeline científico.
- A seleção de regiões é feita digitando coordenadas, conforme solicitado. A seleção por desenho com mouse pode ser adicionada posteriormente.
