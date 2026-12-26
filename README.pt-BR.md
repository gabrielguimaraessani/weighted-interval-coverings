# Coberturas por intervalos associadas a irracionais quadráticos de período dois

**Licença:** CC-BY-4.0

**Preprint no Zenodo (v1.0.0):** [10.5281/zenodo.25643515](https://doi.org/10.5281/zenodo.25643515) ([registro](https://zenodo.org/records/25643515)); todas as versões: [10.5281/zenodo.25643514](https://doi.org/10.5281/zenodo.25643514).

[Preprint em inglês](paper/weighted-interval-coverings.pdf) · [Guia técnico](README.md)

Imagine desenhar segmentos numa reta. Quando dois segmentos se tocam ou se sobrepõem, eles passam a formar uma única faixa. O problema é descobrir quantas faixas separadas restam no final. Os segmentos são determinados por um número inteiro e por cinco regras possíveis, todas ligadas à mesma fração contínua periódica.

Quando o inteiro vale 337, quatro regras produzem seis faixas e a quinta produz sete. A diferença está numa pequena abertura na quarta faixa, entre aproximadamente 9,83108579 e 9,83133317. Quando o inteiro passa a 338, as cinco regras produzem as mesmas seis faixas. A Figura 1 explica por que é preciso acompanhar as faixas certas quando se passa de uma etapa à seguinte.

## O que o artigo demonstra

No modelo finito definido na seção 2, uma única faixa conecta os núcleos dos estágios de 24 até o pico para cada inteiro a partir de 84. O artigo identifica onde ela termina. A quantidade de faixas que ficam à sua direita repete um padrão cujo menor período é 32. O Apêndice A apresenta a prova de conexão e o Apêndice B reduz a contagem superior a comparações exatas entre polinômios.

## O que permanece em aberto

Para contar todas as faixas ainda é preciso controlar a região inferior. A Conjectura 3.3 prevê as condições em que surge uma faixa extra nessa região. Verificamos os cinco casos para cada inteiro de 84 a 401, inclusive. Os 1.590 resultados coincidem com a previsão. A afirmação para todos os inteiros maiores continua em aberto.

## Como reproduzir

Com Python 3.12 e a biblioteca padrão, execute os comandos na raiz do repositório, sem desabilitar as asserções.

```sh
python3 -B experiments/test_model.py -v
python3 -B experiments/verify.py
python3 -B experiments/verify.py --full --workers 4
```

O segundo comando confere os dados arquivados e os exemplos locais. O terceiro também recalcula todos os resultados em arquivos temporários. A tabela [window.csv](results/window.csv) contém as contagens. O arquivo [bands.json](results/bands.json) guarda todos os extremos em aritmética exata. Para conferir uma única regra, consulte [as instruções da enumeração direta](experiments/DIRECT_COUNTS.md).

As duas rotinas de enumeração compartilham a aritmética e parte da projeção. A comparação entre elas confere os atalhos do cálculo conjunto. Uma reprodução independente dessas rotinas ainda seria útil.

## Licença

Este material está licenciado sob a [Creative Commons Atribuição 4.0 Internacional (CC-BY-4.0)](https://creativecommons.org/licenses/by/4.0/). Veja [LICENSE](LICENSE).
