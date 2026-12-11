# Mini-Projeto 2 — Task 2: Minimizar a energia (60 s)

Rede MPLS com 16 nós e 29 ligações. Serviço 1: 15 fluxos com caminho único. Serviço 2: 10 fluxos com par de caminhos disjuntos e proteção 1:1. Disponibilidade das ligações pelo modelo de Vasseur (MTTR = 12 h, CC = 220 km).

Tasks 2 e 3: Multi Start Hill Climbing com soluções iniciais Greedy Randomized, 60 s por cada valor de k. Os candidatos são os k caminhos (ou pares de caminhos) mais curtos em comprimento.

---

| | k = 6 | k = 12 | k = 20 |
|---|---|---|---|
| Disponibilidade S1 | 0,9970720 | 0,9969140 | 0,9969268 |
| Disponibilidade S2 | 0,9999902 | 0,9999902 | 0,9999894 |
| **Energia** | 519,8 | **517,5** | 524,6 |
| Ligações a dormir | 14 | 16 | 17 |
| Investimento | 1736,5 | 2856,5 | 3956,5 |
| Ligações com upgrade | 3 | 5 | 7 |
| Pior carga (Gbps) | 134,30 | 134,30 | 167,80 |
| Carga média (Gbps) | 40,01 | 41,48 | 44,17 |
| Tempo da melhor solução (s) | 6,91 | 50,30 | 46,16 |
| Execuções do Hill Climbing | 86 | 36 | 23 |

<details>
<summary>Ligações com upgrade e a dormir</summary>

| k | Upgrade | A dormir |
|---|---|---|
| 6 | {1-5} {6-8} {13-16} | {1-2} {2-3} {2-4} {2-5} {3-4} {3-6} {3-8} {4-9} {5-7} {11-12} {11-13} {12-14} {13-14} {14-16} |
| 12 | {1-5} {6-8} {8-11} {10-11} {13-16} | {1-2} {2-3} {2-4} {2-5} {3-4} {3-6} {3-8} {4-9} {7-9} {8-12} {9-10} {11-12} {12-13} {12-14} {13-14} {14-16} |
| 20 | {1-5} {6-8} {8-11} {10-11} {11-15} {13-15} {13-16} | {1-2} {2-3} {2-4} {2-5} {3-4} {3-6} {3-8} {4-9} {7-9} {8-12} {9-10} {11-12} {11-13} {12-13} {12-14} {13-14} {14-16} |

</details>

**2.d — Impacto de k:**
- Mais candidatos dão mais liberdade para concentrar o tráfego em menos ligações (14 → 16 → 17 a dormir), mas tornam cada Hill Climbing mais lento: 86 → 36 → 23 execuções em 60 s.
- A melhor energia foi com k = 12. Com k = 20, o algoritmo teve tempo para menos execuções e não chegou a uma solução tão boa.
- Concentrar o tráfego obriga a mais upgrades e a cargas mais altas, por isso o investimento sobe com k.
