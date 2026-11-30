# SIADE 3.0 · Sistema de Análise de Dados, Bioestatística e Bioinformática Ômica

Plataforma científica interativa em **Streamlit**, originada em projeto de Iniciação Científica (PIBIC — Biomedicina **UDF** com apoio da **FAPDF**) e expandida para fluxos de **Bioinformática, Proteômica Quantitativa e Biologia de Sistemas**.

- **Autor / Pesquisador:** Kennedy Anderson Nascimento Santos
- **Orientador PIBIC:** Prof. Dr. Adriano Rios da Silva Santana Leite

## Arquitetura em Dois Eixos + Temas Escuro e Claro

- **Seletor de Tema no Topo da Barra Lateral (`🌙 Escuro | ☀️ Claro`)**: Alternância instantânea entre o tema *Deep Biotech Dark* e o tema *Clean Lab Light*, além de exportação de figuras em **300 DPI** com fundo branco para artigos e dissertações.
- **Exemplo Padrão de Alta Escala**: Ao iniciar, carrega automaticamente `dados_celulas_brancas_100k.csv` (**100.000 células × 20 colunas**) via leitura vetorizada `PyArrow`.

### Entrada de Dados
- **1. Base & Desenho do Estudo (`1_BASE.py`)**: Upload unificado até **500 MiB** (CSV/TSV vetorizado) e **100 MiB** (Excel `.xlsx`), **Upload Pareado Proteômico** (*Matriz `Protein_ID × Amostras` + `Metadados` + `.fasta` opcional*), auto-detecção instantânea de papéis (ID, Grupo, **Doador/Pareamento**, Lote Técnico / *Batch* e Medidas) e quatro bases demonstrativas em 1 clique (**Coorte Proteômica de Neutrófilos — Quiescente · Primed PAF · Ativado fMLP + FASTA**, **Single-Cell Neutrófilos 8k CE-MS/DIA**, **Leucócitos 100k** e **Coorte Proteômica CKD Multi-Batch**).

### Eixo 1 · Bioestatística Clássica
- **2. Amostragem Probabilística (`pages/2_AMOSTRAGEM.py`)**: Aleatória simples, sistemática, estratificada proporcional (maiores restos) e por conglomerados, com comparativo gráfico contra a população.
- **3. Descritiva & Frequências (`pages/3_DISTRIBUIÇÃO DE FREQUÊNCIA.py` / `pages/4_POSIÇÃO E DISPERSÃO.py`)**: Média, mediana, moda, quartis, IIQ, CV%, classes de Sturges, polígono de frequência e tratamento rápido de ausentes.
- **4. Distribuições & Q-Q Plot (`pages/5_DISTRIBUIÇÃO ESTATÍSTICA.py`)**: Densidade KDE multiclasse com paleta acessível, Shapiro-Wilk, Levene e Q-Q Normal.
- **5. Inferência & Grupos (`pages/6_INTERVALO DE CONFIANÇA E TESTE DE HIPOTESE.py`)**: IC *t* (amplo, população finita ou ponderado pelo desenho), Welch, *t* pareado, Mann-Whitney U, ANOVA + $\eta^2$, Kruskal-Wallis, Tukey HSD e contrastes com Holm.
- **5b. Visualização Exploratória (`pages/7_VISUALIZAÇÃO.py`)**: Barras por grupo, perfis multivariáveis (±EP), dispersão com Pearson/Spearman e séries ordenadas.

### Eixo 2 · Bioinformática Ômica & Proteômica Quantitativa
- **6. QC, Ausentes & Normalização Ômica (`pages/10_QC E NORMALIZAÇÃO ÔMICA.py`)**: Diagnóstico de censura *MNAR* (abaixo do LOD) vs. *MAR*, imputação (**KNN**, **Gaussiana MinProb/Perseus**, **½ LOD**, **Mediana**) e normalização (**VSN**, **Mediana Global**, **Quantil**, **Loess M-A**).
- **7. Efeito de Lote — Batch Effect (`pages/11_EFEITO DE LOTE.py`)**: Avaliação por PCA e variância explicada (PVCA), teste $\chi^2$ de confusão Lote × Condição e correção em nível de proteína via **ComBat Empirical Bayes com proteção explícita da covariável biológica**, centragem por lote e *Ratio*.
- **8. Abundância Diferencial & Diagnóstico de *p*-Valores (`pages/9_BIOINFORMÁTICA.py`)**: Estatística *t* moderada (*Empirical Bayes / Limma-style*), Welch ou **Wilcoxon / Mann-Whitney** em lote com **suporte a pareamento por Doador (`Donor_ID`)**, **Volcano Plot** interativo, estimador $\hat{\pi}_0$, **Crítica Maior (*Higher Criticism*) de Tukey**, **linha de controle de Bonferroni (99,75%)**, **envelope de permutação de linhas**, **deconvolução reversa de lombadas** (Breheny et al., 2018) e correção **BH-FDR / BY / Holm**.
- **9. Redes de Co-Abundância & Descoberta de Complexos Proteicos (`pages/12_COMPLEXOS PROTEICOS.py`)**: Matriz de correlação robusta **Biweight Midcorrelation (`Bicor` / WGCNA)**, Spearman ou Pearson em resíduos intra-grupo ou condição específica + filtro **BH-FDR**, detecção de comunidades densas via **Louvain** ou **MCL (*Markov Cluster Algorithm*)**, mapeamento subcelular de **grânulos e maquinaria de neutrófilos** (*NADPH Oxidase*, *Azurófilo*, *Específico*, *Gelatinase*, *Priming/Citoesqueleto*), cruzamento (*Overlay*) com **STRING / BioGRID**, **Novelty Score**, grafo interativo HTML5 e **exportação `.fasta` exclusiva do cluster**.
- **10. Sequências FASTA, Peptídeos Bioativos & Digestão MS (`pages/8_GENÔMICA.py`)**: Suporte a arquivos FASTA até **200 MiB**, conteúdo GC, busca da maior ORF (`AUG` → `STOP`), digestão tríptica *in silico* (`[M+H]+`, **Carga Líquida pH 7,4**, **pI**, índice **GRAVY**, **Momento Hidrofóbico $\mu H$ de Eisenberg**) e projeção em **Roda Helicoidal ($\alpha$-Hélice)** para análise de anfipaticidade de peptídeos de defesa (ex.: Catelicidina **LL-37 / `CAMP`**).

## Execução e Testes

```powershell
.\.venv\Scripts\python.exe -m streamlit run 1_BASE.py
.\.venv\Scripts\python.exe -B -m unittest -v
```

*(Para ativar limites conservadores de hospedagem pública gratuita, defina `SIADE_CLOUD=1` no ambiente.)*
