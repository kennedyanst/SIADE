import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


def simular(cenario, n, semente):
    rng = np.random.default_rng(semente)
    valores = rng.uniform(size=n)
    if cenario == "Mistura com sinais":
        indice = rng.choice(n, n // 5, replace=False)
        valores[indice] = rng.beta(0.25, 1, len(indice))
    elif cenario == "Valores discretos":
        valores = np.ceil(valores * 10) / 10
    return pd.DataFrame({"Hipótese": [f"H{i+1}" for i in range(n)], "p bruto": valores})


def ajustar(tabela, coluna, alfa, metodo):
    p = pd.to_numeric(tabela[coluna], errors="coerce")
    if p.empty or p.isna().any() or not p.between(0, 1).all():
        raise ValueError(
            "A família de testes precisa estar completa, com um p bruto entre 0 e 1 por linha. Confira valores ausentes e o separador decimal."
        )
    rejeita, ajustados, *_ = multipletests(p, alpha=alfa, method=metodo)
    return pd.DataFrame({"p bruto": p.to_numpy(), "p ajustado": ajustados, "Selecionada": rejeita})
