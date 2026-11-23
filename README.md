# SIADE · Sistema de Análise de Dados e Estatística

Projeto de iniciação científica em Biomedicina do Centro Universitário do Distrito Federal (UDF), com apoio da FAPDF. Bolsista: Kennedy Anderson Nascimento Santos. Orientador: Prof. Dr. Adriano Rios da Silva Santana Leite. Período: 01/10/2023 a 01/10/2024.

**Versão 2.0.0**

## Executar

Na raiz do projeto, com Python 3.12:

~~~powershell
python -m venv .venv
.\.venv\Scripts\python -m pip install -r requirements.txt
.\.venv\Scripts\python -m streamlit run 1_BASE.py
~~~

O ambiente de referência usa Python 3.12.3. As versões das dependências diretas estão em [requirements.txt](requirements.txt).

## Percurso

Na Base, escolha um CSV, uma aba de Excel ou a base sintética de células brancas, gerada no aplicativo com semente fixa. Confira a prévia, as medidas, suas unidades e a coluna de agrupamento e o identificador da unidade experimental. A confirmação inicia um estudo na sessão do navegador. Trocar de arquivo inicia um novo conjunto de versões. Abrir outra aba ou recarregar a sessão pode descartar o trabalho em memória.

O menu **Módulos** dá acesso à amostragem, frequências, posição e dispersão, distribuições, inferência, visualização, genômica e bioinformática. Salvar uma amostra conserva as linhas sorteadas e a semente. Preencher valores ausentes cria outra versão. As páginas de análise usam a versão ativa e permitem voltar à original.

A tela de inferência identifica a unidade experimental e distingue a média de um grupo, os contrastes bilaterais, a ANOVA global e as comparações múltiplas. O teste pareado exige um identificador individual. O módulo FASTA aceita registros de nucleotídeos, permite conferir seus cabeçalhos e baixar cada registro com rótulo genérico ou com o cabeçalho original.

Em **Bioinformática**, simule valores de p sob a hipótese nula, uma mistura com sinais ou testes discretos. Também é possível analisar todos os valores de p brutos de um contraste importado. O módulo apresenta o histograma, uma faixa de referência pontual opcional, o ajuste BH, BY ou Holm e a tabela por hipótese. [Artigo de Breheny, Stromberg e Lambert](https://doi.org/10.3390/ht7030023)

O CSV usa ponto e vírgula e decimal com vírgula. O PNG reproduz a figura. O JSON padrão guarda os parâmetros gerais, a versão do SIADE e a data. A opção de resumo detalhado acrescenta os campos disponíveis de origem, histórico e cabeçalhos, incluindo o hash do arquivo e as linhas do resultado para tabelas de até 100 linhas. CSV e PNG contêm os dados e rótulos exibidos.

## Publicar a V2 no Streamlit Community Cloud

Envie ao GitHub a branch de distribuição `codex/siade-v2` ou coloque o conteúdo do ZIP de distribuição na raiz de um repositório próprio. Configure o arquivo de entrada `1_BASE.py` e o Python 3.12 em **Advanced settings**. As dependências estão na raiz e o tema está em `.streamlit/config.toml`. A aplicação funciona sem credenciais. [Guia oficial de publicação](https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/deploy)

Antes de divulgar o endereço, abra a aplicação hospedada em duas sessões independentes. Na primeira, importe a base de exemplo, confirme o mapeamento, gere uma amostra e baixe uma tabela. Na segunda, abra Bioinformática em modo de simulação e confirme que o estudo da primeira sessão não aparece. Confira os logs da inicialização e de eventuais reinícios. Cronometre a abertura após a hibernação e registre a versão aprovada. Para uma substituição da V1, mantenha seu endereço anterior disponível durante o piloto. Se a V2 falhar, volte a divulgar a versão estável. Para revisões futuras da V2, reverta na branch publicada o commit que causou a regressão.

Use somente dados sintéticos ou autorizados para o serviço. Os arquivos são processados no servidor e as tabelas do estudo permanecem na sessão. **Encerrar estudo e limpar dados** encerra o estudo atual. O aplicativo aceita CSV até 12 MiB, XLSX até 3 MiB e FASTA até 1 MiB. A tabela pode ter até 100 mil linhas, 120 colunas e 600 mil células. O estudo admite até oito versões, com verificação de 96 MiB de tabelas ao criar uma versão derivada. Esses limites são controles do aplicativo. A capacidade simultânea e os tempos reais de inicialização dependem da instância hospedada.

## Verificação

~~~powershell
python -B -m unittest -v
~~~

A suíte usa dados sintéticos e cobre importação, preservação de identificadores, sessões, amostragem, inferência, múltiplos testes, exportação e FASTA multirregistro. Os resultados independentes de referência podem ser recalculados com `Rscript referencias_v2.R` no Windows. O R é usado apenas para conferência. A validação de instalação em Linux ficou prevista para o empacotamento do instalável.

Referências dos métodos: [IC da média, NIST](https://www.itl.nist.gov/div898/handbook/eda/section3/eda352.htm), [t independente e Welch, SciPy](https://docs.scipy.org/doc/scipy-1.13.0/reference/generated/scipy.stats.ttest_ind.html), [t pareado, SciPy](https://docs.scipy.org/doc/scipy-1.13.0/reference/generated/scipy.stats.ttest_rel.html) e [Tukey, statsmodels](https://www.statsmodels.org/stable/generated/statsmodels.stats.multicomp.pairwise_tukeyhsd.html).
