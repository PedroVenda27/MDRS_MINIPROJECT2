# MDRS — Mini-Projeto 2

**Engenharia de tráfego de redes de telecomunicações**

Modelação e Desempenho de Redes e Serviços · Mestrado em Engenharia de Computadores e Telemática · Universidade de Aveiro · 2026/2027

---

## Objetivo

Rede MPLS de um ISP com 16 nós e 29 ligações, com dois serviços unicast:

- **Serviço 1** (15 fluxos): um único caminho por fluxo;
- **Serviço 2** (10 fluxos): par de caminhos disjuntos com proteção 1:1.

| Task | O que se faz |
|---|---|
| **1** | Solução de máxima disponibilidade: disponibilidade, capacidade e investimento, cargas e energia |
| **2** | Multi Start Hill Climbing (Greedy Randomized) para **minimizar a energia**, com k = 6, 12 e 20 |
| **3** | Multi Start Hill Climbing (Greedy Randomized) para **minimizar o investimento**, com k = 6, 12 e 20 |
| **4** | Comparação das três soluções: disponibilidade, energia e investimento |

---

## Estrutura do repositório

```
├── README.md
├── ENUNCIADO/                       Enunciado do Mini-Projeto 2
├── REPORTS/                         Resultados de cada Task (.md)
├── REPORT_LATEX/                    Relatório em LaTeX (Overleaf)
└── WORK/
    ├── InputDataProject2.mat        Dados da rede e dos fluxos
    ├── EXERCICIO 1/                 Script da Task 1 (+ resultados .mat)
    ├── EXERCICIO 2/                 Script da Task 2 (+ resultados .mat)
    ├── EXERCICIO 3/                 Script da Task 3 (+ resultados .mat)
    ├── EXERCICIO 4/                 Script da Task 4
    └── MATLABcodes/                 Funções originais fornecidas (só referência)
```

Cada script `MiniProject2_ExN_Jose_Fernandes_Pedro_Venda.m` é autónomo: tem no fim todas as funções de que precisa, incluindo cópias das funções fornecidas `calcLinkBand1to1`, `calcLinkLoads`, `kShortestPath` e `kShortestPathPairs`.

---

## Como executar

Abrir cada pasta `WORK/EXERCICIO N` no MATLAB e correr o script, por esta ordem:

1. `EXERCICIO 1` (~2 min)
2. `EXERCICIO 2` (~4–5 min: 60 s por cada k)
3. `EXERCICIO 3` (~4–5 min)
4. `EXERCICIO 4` (segundos; lê os resultados guardados pelas Tasks 1 a 3)

---

## Principais resultados

| Solução | Disp. S1 | Disp. S2 | Investimento | Energia | Ligações a dormir |
|---|---|---|---|---|---|
| Task 1 (máx. disponibilidade) | **0,9973600** | **0,9999908** | 2311,0 | 722,6 | 7 |
| Task 2 (mín. energia, k = 12) | 0,9969140 | 0,9999902 | 2856,5 | **517,5** | 16 |
| Task 3 (mín. investimento, k = 6) | 0,9972011 | 0,9999908 | **557,0** | 737,5 | 3 |

Minimizar a energia obriga a concentrar o tráfego (mais upgrades); minimizar o investimento obriga a espalhá-lo (mais ligações ligadas). A disponibilidade muda pouco.

---

## Resultados detalhados

- [Task 1](REPORTS/MiniProject2_Task1.md)
- [Task 2](REPORTS/MiniProject2_Task2.md)
- [Task 3](REPORTS/MiniProject2_Task3.md)
- [Task 4](REPORTS/MiniProject2_Task4.md)
