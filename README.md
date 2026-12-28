# PMSB — o Problema do Mapeamento de Sequências em Grafos de De Bruijn

Implementações em C++ do meu doutorado em Ciência da Computação (FACOM/UFMS, 2024): algoritmos exatos e heurísticas para comparar uma sequência de DNA com um conjunto de sequências representado por um grafo.

O mapeamento tradicional usa uma única sequência de referência, que representa mal a variedade de uma população. Um grafo de De Bruijn guarda várias sequências ao mesmo tempo e reduz esse viés.

## Simulador interativo

Uma página que executa o algoritmo exato da variante 1 passo a passo no navegador: monta o grafo de De Bruijn, roda o Dijkstra no grafo de multicamadas e mostra o alinhamento ótimo.

* English: https://lucasbarbosarocha.github.io/PMSB/?lang=en
* Português: https://lucasbarbosarocha.github.io/PMSB/?lang=pt

O código da página está em `docs/` e é publicado pelo GitHub Pages. Não é o programa original rodando: é uma versão em JavaScript do mesmo algoritmo, conferida contra a implementação deste repositório.

## PMSB

Dadas uma sequência `s` e um grafo de De Bruijn `G`, encontrar o menor percurso `p`
em `G` tal que a sequência induzida por `p` seja a mais parecida possível com `s`.

A [tese](https://posgraduacao.ufms.br/portal/trabalho-arquivos/download/13479) (cópia em `Tese_doutorado.pdf`) trata três variantes desse problema, dependendo de
**onde** as mudanças são permitidas para aproximar `s` de `G`:

| Pasta         | Variante                                             | Onde muda              | Status                                  |
|---------------|-------------------------------------------------------|-------------------------|------------------------------------------|
| `variante1/`  | mudanças na **sequência** (Cap. 5)                    | `s`                     | implementada: algoritmo exato + 4 heurísticas |
| `variante2/`  | mudanças no **grafo** (Cap. 6)                        | `G`                     | implementada: algoritmo exato polinomial (BMTC) |
| `variante3/`  | mudanças em **ambos**, sequência e grafo              | `s` e `G`               | não implementada — problema NP-completo, sem software próprio |

Entre em cada pasta para o `README.md` com detalhes de execução, formato de
entrada/saída e exemplos.

## Como os algoritmos funcionam

No grafo de De Bruijn, cada vértice é um **k-mer** (palavra de tamanho _k_), e há um arco entre dois vértices quando os últimos _k_ - 1 caracteres do primeiro são os primeiros _k_ - 1 do segundo.

**Mudanças na sequência (`variante1/`)**

* **BSMT (`bmt`), exato:** converte o grafo de De Bruijn em um grafo de sequência, monta uma camada por caractere de `s` e busca o caminho de menor custo com Dijkstra. Há uma versão que calcula só a distância, chamada de BSMT_d na tese, em `variante1/bmt_only_cost/`.
* **Heurística 1 (`bmt_h1`):** ancora no grafo os k-mers de `s` que já existem nele, as **sementes**, e usa o BSMT só nos trechos entre elas, em uma parte do grafo. `bmt_h1_b` é a mesma ideia com o grafo construído pela biblioteca Bifrost.
* **Heurística 2 (`bmt_h2`):** estende cada semente para a direita, permitindo substituições, e devolve o passeio mais longo.
* **Heurística 3 (`bmt_h3`):** como a 2, mas também permite exclusões na sequência.

**Mudanças no grafo (`variante2/`)**

* **BMTC (`btl`), exato:** troca rótulos de vértices até que o grafo contenha `s`. Como a troca também cria arcos novos, o problema se reduz a um emparelhamento de custo mínimo, resolvido em tempo polinomial.

## Resultados

Valores do Capítulo 7 da tese; cada linha é a média de 100 testes. A **distância** é o número de edições entre `s` e a sequência encontrada no grafo: quanto menor, melhor, e o exato é o mínimo possível.

**Sequências de 1.000 a 10.000 caracteres** (Tabelas 7.11 e 7.12)

| k | Exato (BSMT_d) | h1_b | h1 | h2 | h3 | Tempo das heurísticas |
|---|---|---|---|---|---|---|
| 5 | 8,25 | 9,99 | 12,99 | 54,76 | 26,86 | 5,6 a 6,4 s |
| 10 | 2.363,48 | 5.149,13 | 5.167,46 | 5.188,08 | 5.173,57 | 198 a 277 s |
| 20 | 5.278,52 | 5.381,95 | 5.388,52 | 5.382,62 | 5.382,66 | 226 a 259 s |

**Comparação com ferramentas da literatura** (_Escherichia coli_, comprimento médio 100, k = 10, Tabela 7.15)

| | Exato (BSMT_d) | h1_b | h1 | h2 | h3 | BGREAT | BrownieAligner |
|---|---|---|---|---|---|---|---|
| Distância | 31,26 | 51,14 | 53,68 | 58,39 | 54,79 | 55,61 | 65,06 |
| Tempo (s) | - | 71,13 | 74,63 | 95,36 | 88,74 | 5,16 | 6,02 |

* Quanto mais sementes a sequência tem no grafo, melhor o resultado. Com k = 5, a heurística 1 fica perto do exato.
* Com k = 20 há poucas sementes. As distâncias ficam próximas do exato, mas isso não indica um bom mapeamento: a sequência encontrada pode ser muito curta.
* As heurísticas 1 e 3 chegaram a distâncias um pouco menores que as do BGREAT e do BrownieAligner, mas essas ferramentas são bem mais rápidas.
* O BSMT, que devolve o mapeamento completo, não processa grafos com mais de 1.000 k-mers, por consumo de memória. O BSMT_d vai além, mas passou de 24 horas em alguns casos.
* No BMTC, com sequências de comprimento médio 5.566, o tempo médio ficou entre 6,83 s (k = 10) e 13,43 s (k = 30).

## Execução rápida

Requisito: `g++`. No Linux:

```
cd variante1/bmt
./build.sh
./run_examples.sh
```

O `build.sh` compila o exato e as heurísticas; `bmt_h1_b` só é compilada se a Bifrost já estiver pronta (ver `variante1/bmt/README.md`). O `run_examples.sh` roda todos com a sequência de exemplo.

## Painel web (compilar e executar pelo navegador)

```
python3 webui/server.py
```

Abre em `http://localhost:8765` — escolha a ferramenta, compile com um
clique, suba o grafo e a sequência, aperte "Executar" e veja o resultado
(custo destacado quando a ferramenta reporta um). Cada execução fica salva
em `<pasta-da-ferramenta>/results/`. Detalhes e limitações em
`webui/README.md`. Requer Python até a versão 3.12, porque o servidor usa o módulo `cgi`,
removido no 3.13.

## Publicações

* L. B. Rocha. **O Problema do Mapeamento de Sequências em Grafos de De Bruijn**. Tese de doutorado, FACOM/UFMS, 2024. [PDF no site da UFMS](https://posgraduacao.ufms.br/portal/trabalho-arquivos/download/13479)
* L. B. Rocha, S. S. Adi, E. Araujo. **Heuristics for the de Bruijn Graph Sequence Mapping Problem**. ICCSA, 2023. [Springer](https://link.springer.com/chapter/10.1007/978-3-031-36805-9_11)

## Autores/Colaboradores

* Lucas Barbosa Carinhanha Rocha
* Francisco Eloi Soares de Araujo
* Said Sadique Adi

## Agradecimentos
* Universidade Federal de Mato Grosso do Sul
* CAPES
