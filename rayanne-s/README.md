# Modelagem do campo de pressão acústica associado a eventos microssísmicos pela equação de Helmholtz

**Aluna** Rayanne Soares Jesus da Silva  
**Disciplina:** GA-033- Trabalho Final  

## 1. Descrição do problema

O código resolve numericamente a equação de Helmholtz bidimensional pelo Método dos Elementos Finitos (MEF), utilizando o FreeFEM. Nesta ocasião, considera-se um fluido homogêneo em um domínio retangular, com fonte acústica gaussiana centralizada, condições de Dirichlet homogêneas nas fronteiras laterais e condições de Neumann homogêneas nas fronteiras superior e inferior. Além disso, são utilizados elementos finitos lagrangianos de primeira ordem (P1) e o solver direto UMFPACK.

## 2. Arquivo do código

- `helmholtz_Rayanne.edp`: geração da malha, definição do espaço de aproximação, implementação da formulação fraca, resolução do sistema linear e visualização dos resultados.

## 3. Requisitos e instalação

- FreeFEM, versão 4.17.
- Windows (ambiente utilizado nas simulações).
- Instalação do FreeFEM com suporte ao solver UMFPACK e à visualização gráfica.

Para baixar o software, acessei o site: <https://github.com/FreeFem/FreeFem-sources/releases>. Neste link, há também instalação para outros sistemas.


## 4. Reprodução dos resultados

1. Baixar ou clonar o repositório e acesse a pasta `rayanne-s`.
2. Abrir o arquivo `helmholtz_Rayanne.edp`. Repare que o codigo-fonte esta disponibilizado em extensao `.edp`, pois corresponde ao formato padrao do FreeFEM.
3. Quando aparecer a mensagem `Digite a frequencia em Hz:`, informar a frequencia utilizada `10` e pressionar Enter.
4. Irao aparecer os resultados numericos no terminal e a janela da malha triangular. Pressionar Enter na janela gráfica para avançar para o campo de pressão acústica, que foi exposto nos resultados do trabalho.
5. Finalizar a execucao e repetir o procedimento para as frequencias de 25, 50 e 75 Hz.


## 5. Parâmetros utilizados

| Parâmetro | Valor |
| --- | ---: |
| Comprimento do domínio | 100 m |
| Altura do domínio | 50 m |
| Velocidade acústica | 1500 m/s |
| Centro da fonte | (50, 25) m |
| Parâmetro de dispersão da fonte | 3 m |
| Amplitude da fonte | 1 |
| Subdivisões horizontais | 100 |
| Subdivisões verticais | 50 |
| Elementos triangulares | 10000 |
| Vértices e graus de liberdade totais | 5151 |
| Graus de liberdade livres | 5049 |

## 6. Resultados esperados

O terminal apresenta a frequência, o número de onda, o comprimento de onda, as características da malha e os valores mínimo e máximo da pressão calculada.

| Frequência (Hz) | Número de onda (m⁻¹) | Comprimento de onda (m) | Pressão mínima | Pressão máxima |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 0,04189 | 150 | -29,8818 | ≈ 0 |
| 25 | 0,10472 | 60 | -21,4071 | 11,5626 |
| 50 | 0,20944 | 30 | -15,8194 | 18,8993 |
| 75 | 0,31416 | 20 | -18,9837 | 19,0459 |

São exibidas duas janelas gráficas em sequência: a malha triangular e o campo de pressão acústica. Os resultados podem apresentar pequenas diferenças numéricas dependendo da instalação e do ambiente computacional. As figuras não são salvas automaticamente pelo código.

