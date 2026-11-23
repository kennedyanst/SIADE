from collections import Counter

import pandas as pd


CODIGOS = {
    "GCU": "Alanina (Ala)",
    "GCC": "Alanina (Ala)",
    "GCA": "Alanina (Ala)",
    "GCG": "Alanina (Ala)",
    "CGU": "Arginina (Arg)",
    "CGC": "Arginina (Arg)",
    "CGA": "Arginina (Arg)",
    "CGG": "Arginina (Arg)",
    "AGA": "Arginina (Arg)",
    "AGG": "Arginina (Arg)",
    "AAU": "Asparagina (Asn)",
    "AAC": "Asparagina (Asn)",
    "UGU": "Cisteína (Cys)",
    "UGC": "Cisteína (Cys)",
    "UUU": "Fenilalanina (Phe)",
    "UUC": "Fenilalanina (Phe)",
    "GGU": "Glicina (Gly)",
    "GGC": "Glicina (Gly)",
    "GGA": "Glicina (Gly)",
    "GGG": "Glicina (Gly)",
    "CAA": "Glutamina (Gln)",
    "CAG": "Glutamina (Gln)",
    "CAU": "Histidina (His)",
    "CAC": "Histidina (His)",
    "AUU": "Isoleucina (Ile)",
    "AUC": "Isoleucina (Ile)",
    "AUA": "Isoleucina (Ile)",
    "UUA": "Leucina (Leu)",
    "UUG": "Leucina (Leu)",
    "CUU": "Leucina (Leu)",
    "CUC": "Leucina (Leu)",
    "CUA": "Leucina (Leu)",
    "CUG": "Leucina (Leu)",
    "AAA": "Lisina (Lys)",
    "AAG": "Lisina (Lys)",
    "AUG": "Metionina (Met)",
    "CCU": "Prolina (Pro)",
    "CCC": "Prolina (Pro)",
    "CCA": "Prolina (Pro)",
    "CCG": "Prolina (Pro)",
    "UAA": "STOP",
    "UAG": "STOP",
    "UGA": "STOP",
    "UCU": "Serina (Ser)",
    "UCC": "Serina (Ser)",
    "UCA": "Serina (Ser)",
    "UCG": "Serina (Ser)",
    "AGU": "Serina (Ser)",
    "AGC": "Serina (Ser)",
    "UAU": "Tirosina (Tyr)",
    "UAC": "Tirosina (Tyr)",
    "ACU": "Treonina (Thr)",
    "ACC": "Treonina (Thr)",
    "ACA": "Treonina (Thr)",
    "ACG": "Treonina (Thr)",
    "UGG": "Triptofano (Trp)",
    "GUU": "Valina (Val)",
    "GUC": "Valina (Val)",
    "GUA": "Valina (Val)",
    "GUG": "Valina (Val)",
    "GAU": "Ácido aspártico (Asp)",
    "GAC": "Ácido aspártico (Asp)",
    "GAA": "Ácido glutâmico (Glu)",
    "GAG": "Ácido glutâmico (Glu)",
}


def registros_fasta(conteudo):
    if len(conteudo) > 1024**2:
        raise ValueError("Use um FASTA de até 1 MiB.")
    registros = []
    titulo = None
    partes = []
    for linha in conteudo.decode("utf-8-sig").splitlines():
        linha = linha.strip()
        if not linha:
            continue
        if linha.startswith(">"):
            if titulo is not None:
                registros.append((titulo, "".join(partes)))
            if len(registros) >= 500:
                raise ValueError("Use até 500 registros por arquivo.")
            titulo, partes = linha[1:].strip(), []
            if not titulo:
                raise ValueError("Cada registro precisa de um cabeçalho após o sinal >.")
        elif titulo is None:
            raise ValueError("O arquivo deve começar com um cabeçalho FASTA.")
        else:
            trecho = "".join(linha.split()).upper()
            if set(trecho) - set("ACGTURYSWKMBDHVN"):
                raise ValueError("Este módulo recebe nucleotídeos DNA ou RNA em notação IUPAC.")
            partes.append(trecho)
    if titulo is not None:
        registros.append((titulo, "".join(partes)))
    if not registros or any(not seq for _, seq in registros):
        raise ValueError("Há um registro sem sequência ou o arquivo está vazio.")
    return registros


def composicao(seq):
    rna = seq.replace("T", "U")
    contagens = Counter()
    vizinhos = Counter()
    anterior = None
    for i in range(0, len(rna) - 2, 3):
        codon = rna[i : i + 3]
        amino = CODIGOS.get(codon, "Ambíguo")
        contagens[(amino, codon)] += 1
        if amino in ("STOP", "Ambíguo"):
            anterior = None
            continue
        if anterior is not None:
            vizinhos[(anterior, amino)] += 1
        anterior = amino
    tabela = pd.DataFrame(
        [{"Aminoácido": aa, "Códon": c, "Quantidade": n} for (aa, c), n in contagens.most_common()],
        columns=["Aminoácido", "Códon", "Quantidade"],
    )
    arestas = pd.DataFrame(
        [{"Anterior": a, "Seguinte": b, "Ocorrências": n} for (a, b), n in vizinhos.most_common()],
        columns=["Anterior", "Seguinte", "Ocorrências"],
    )
    return tabela, arestas
