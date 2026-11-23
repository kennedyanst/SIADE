import math

import streamlit as st

from analises import finitos, frequencias
from interface import ajuda, configurar_pagina, dados, derivar, eixo, medida, metadados, resultado


configurar_pagina("Frequências")
estudo, nome, df = dados("Frequências")
m = medida(estudo)
with st.expander("Tratar valores ausentes"):
    metodo = st.selectbox("Preenchimento na medida selecionada", ["Mediana", "Média", "Moda", "Zero"])
    ausentes = int(df[m].isna().sum())
    st.caption(
        f"{ausentes} valores ausentes em {m}. O tratamento cria uma versão com as demais colunas preservadas."
    )
    if st.button("Criar versão tratada", disabled=ausentes == 0):
        x = finitos(df[m])
        modos = x.mode()
        if (x.empty and metodo != "Zero") or (metodo == "Moda" and len(modos) != 1):
            st.warning("Escolha um método com um valor de substituição definido para esta medida.")
        else:
            valor = {
                "Zero": 0,
                "Mediana": x.median(),
                "Média": x.mean(),
                "Moda": modos.iloc[0] if len(modos) else None,
            }[metodo]
            nova = df.copy()
            nova[m] = nova[m].fillna(valor)
            derivar(
                estudo,
                nome,
                nova,
                f"{m} · {metodo}",
                {"tratamento": metodo, "coluna": m, "valor": valor, "substituições": ausentes},
            )
            st.rerun()
x = finitos(df[m])
if x.empty:
    st.info("A medida selecionada não tem valores válidos nesta versão.")
    st.stop()
maximo = min(200, len(x)) if x.nunique() > 1 else 1
k = st.number_input("Número de classes", 1, maximo, min(maximo, math.ceil(1 + math.log2(len(x)))))
tab = frequencias(x, k)
st.subheader(eixo(estudo, m))
st.write(
    f"Amplitude de {x.max()-x.min():.5g} · largura de classe {tab['Até'].iat[0]-tab['De'].iat[0]:.5g} · {len(x)} valores válidos · {len(df)-len(x)} ausentes"
)
ajuda(
    "O padrão usa a regra de Sturges. Cada classe inclui seu limite inferior. A última também inclui o limite superior. As porcentagens usam o número de medidas válidas."
)
resultado(
    tab,
    metadados(estudo, nome, medida=m, classes=k, válidos=len(x), amplitude=x.max() - x.min()),
    "frequencias",
)
