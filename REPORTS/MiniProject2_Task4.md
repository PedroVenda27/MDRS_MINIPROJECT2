# Mini-Projeto 2 — Task 4: Comparação

Rede MPLS com 16 nós e 29 ligações. Serviço 1: 15 fluxos com caminho único. Serviço 2: 10 fluxos com par de caminhos disjuntos e proteção 1:1. Disponibilidade das ligações pelo modelo de Vasseur (MTTR = 12 h, CC = 220 km).

Tasks 2 e 3: Multi Start Hill Climbing com soluções iniciais Greedy Randomized, 60 s por cada valor de k. Os candidatos são os k caminhos (ou pares de caminhos) mais curtos em comprimento.

---

| Solução | Disp. S1 | Disp. S2 | Investimento | Upgrades | Energia | A dormir | Pior carga | Carga média |
|---|---|---|---|---|---|---|---|---|
| Task 1 (máx. disponibilidade) | **0,9973600** | **0,9999908** | 2311,0 | 4 | 722,6 | 7 | 87,60 | 35,26 |
| Task 2 (mín. energia, k = 12) | 0,9969140 | 0,9999902 | 2856,5 | 5 | **517,5** | 16 | 134,30 | 41,48 |
| Task 3 (mín. investimento, k = 6) | 0,9972011 | 0,9999908 | **557,0** | 1 | 737,5 | 3 | 78,70 | 36,74 |

**Compromissos:**
- **Disponibilidade:** a Task 1 é a melhor, como esperado. As diferenças são pequenas, sobretudo no Serviço 2, que tem proteção 1:1 e fica sempre acima de 0,99999.
- **Energia:** a Task 2 gasta cerca de 28% menos do que a Task 1, porque põe 16 ligações a dormir. Em troca, concentra o tráfego (pior carga de 134 Gbps), precisa do maior investimento e tem a menor disponibilidade no Serviço 1, porque usa caminhos mais longos.
- **Investimento:** a Task 3 precisa só de 1 upgrade (cerca de 4 vezes menos do que a Task 1). Para isso espalha o tráfego por quase todas as ligações, por isso gasta a maior energia (só 3 a dormir) e tem a menor pior carga.
- **Conclusão:** minimizar a energia e minimizar o investimento são objetivos opostos. Poupar energia exige concentrar o tráfego, o que obriga a upgrades; poupar no investimento exige espalhar o tráfego, o que mantém as ligações ligadas.
