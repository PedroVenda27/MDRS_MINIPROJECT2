# Mini-Projeto 2 — Task 3: Minimizar o investimento (60 s)

Rede MPLS com 16 nós e 29 ligações. Serviço 1: 15 fluxos com caminho único. Serviço 2: 10 fluxos com par de caminhos disjuntos e proteção 1:1. Disponibilidade das ligações pelo modelo de Vasseur (MTTR = 12 h, CC = 220 km).

Tasks 2 e 3: Multi Start Hill Climbing com soluções iniciais Greedy Randomized, 60 s por cada valor de k. Os candidatos são os k caminhos (ou pares de caminhos) mais curtos em comprimento.

---

| | k = 6 | k = 12 | k = 20 |
|---|---|---|---|
| Disponibilidade S1 | 0,9972011 | 0,9972011 | 0,9972011 |
| Disponibilidade S2 | 0,9999908 | 0,9999908 | 0,9999908 |
| **Investimento** | **557,0** | **557,0** | **557,0** |
| Ligações com upgrade | 1: {14-16} | 1: {14-16} | 1: {14-16} |
| Energia | 737,5 | 737,5 | 737,5 |
| Ligações a dormir | 3: {2-4} {4-9} {12-13} | 3: {2-4} {4-9} {12-13} | 3: {2-4} {4-9} {12-13} |
| Pior carga (Gbps) | 78,70 | 78,70 | 78,70 |
| Carga média (Gbps) | 36,74 | 36,93 | 36,71 |
| Tempo da melhor solução (s) | 3,98 | 2,35 | 4,43 |
| Execuções do Hill Climbing | 75 | 33 | 18 |

**3.d — Impacto de k:**
- Os três valores de k chegam ao mesmo investimento mínimo (557,0, com um único upgrade) em poucos segundos. Com k = 6 já há candidatos suficientes para espalhar o tráfego.
- Um k maior só reduz o número de execuções do Hill Climbing (75 → 33 → 18), sem melhorar o resultado.
