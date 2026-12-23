# Simulador de Lançamento de Projéteis

[Read this README in English](README.md)

Este é meu primeiro projeto de programação voltado à Física e à Engenharia Computacional. Nele, desenvolvi um simulador de lançamento de projéteis em Python para estudar como diferentes modelos de resistência do ar alteram o movimento de um objeto.

A ideia começou com o lançamento oblíquo tradicional, mas foi ganhando corpo à medida que fui estudando as equações do movimento, soluções analíticas, integração numérica e energia mecânica. O resultado é um programa que permite executar três modelos separadamente e comparar seus resultados sob as mesmas condições iniciais.

Mais do que obter uma trajetória bonita em um gráfico, meu objetivo foi entender o que cada modelo representa, como transformar suas equações em código e quais limitações aparecem quando usamos métodos numéricos.

## O que o simulador faz

Atualmente, o projeto trabalha com três modelos:

- **Modelo ideal:** considera aceleração externa constante e não inclui resistência do ar.
- **Arrasto linear:** considera uma força de resistência proporcional à velocidade. O código calcula a solução analítica e também usa Euler explícito para comparar os resultados.
- **Arrasto quadrático:** considera uma força de resistência proporcional ao quadrado da velocidade. O movimento é calculado numericamente pelo método de Euler explícito.

Em cada modelo, o simulador calcula grandezas como posição, velocidade, tempo de voo, alcance, altura máxima, velocidade no impacto e energia. Também gera gráficos para ajudar a visualizar o comportamento do movimento.

## Modelos físicos

O movimento é bidimensional, nos eixos horizontal (`x`) e vertical (`y`). Considero o projétil como uma partícula de massa constante, e a aceleração externa não muda durante uma simulação.

A posição inicial é `(x0, y0)` e a velocidade inicial tem componentes `Vx` e `Vy`. O eixo vertical aponta para cima, e considero o solo na posição `y = 0`. Para simular a gravidade próxima à superfície da Terra, uso normalmente `ax = 0` e `ay = -9.81 m/s²`.

### 1. Modelo ideal — sem resistência do ar

Este é o modelo mais simples e serve como referência para os outros dois. Como não existe força de arrasto, a aceleração é constante:

```text
a = (ax, ay)
```

As posições e velocidades são calculadas diretamente pelas equações analíticas:

```text
x(t)  = x0 + Vx*t + 0.5*ax*t²
y(t)  = y0 + Vy*t + 0.5*ay*t²

vx(t) = Vx + ax*t
vy(t) = Vy + ay*t
```

Como não preciso aproximar o movimento passo a passo, esse modelo também funciona como uma referência para avaliar os resultados dos modelos com arrasto.

### 2. Modelo de arrasto linear

Neste modelo, a força de resistência tem sentido contrário ao movimento e seu módulo é proporcional à velocidade:

```text
Fd = -b*v
```

`b` é o coeficiente de arrasto linear, medido em kg/s. Aplicando a segunda lei de Newton, obtenho:

```text
a = a_ext - (b/m)*v
```

Para uma aceleração externa constante, é possível encontrar uma solução analítica para a velocidade. As componentes ficam:

```text
vx(t) = (Vx - m*ax/b)*exp(-b*t/m) + m*ax/b
vy(t) = (Vy - m*ay/b)*exp(-b*t/m) + m*ay/b
```

As posições também são calculadas analiticamente, integrando as expressões da velocidade:

```text
x(t) = x0 + (m/b)*(Vx - m*ax/b)*(1 - exp(-b*t/m)) + (m*ax/b)*t
y(t) = y0 + (m/b)*(Vy - m*ay/b)*(1 - exp(-b*t/m)) + (m*ay/b)*t
```

Além da solução analítica, implementei o método de Euler explícito para calcular o movimento numericamente. Assim, consigo comparar as duas abordagens e observar o erro introduzido pela integração numérica.

O código determina o instante de impacto a partir da posição vertical analítica. Dependendo das condições iniciais, pode identificar um impacto imediato, encontrar um impacto posterior ou indicar que o projétil não retorna ao solo. Quando necessário, a busca da raiz utiliza `scipy.optimize.brentq`.

### 3. Modelo de arrasto quadrático

Aqui, a resistência depende do quadrado do módulo da velocidade. A força de arrasto é:

```text
Fd = -0.5*rho*Cd*A*|v|*v
```

Os parâmetros são:

- `rho`: densidade do fluido, em kg/m³;
- `Cd`: coeficiente de arrasto, adimensional;
- `A`: área frontal do projétil, em m²;
- `m`: massa do projétil, em kg.

Para simplificar a equação, defino:

```text
k = rho*Cd*A/(2*m)
```

Com isso, a aceleração fica:

```text
a = a_ext - k*|v|*v
```

Em componentes, o módulo da velocidade é `sqrt(vx² + vy²)`, então:

```text
ax = ax_ext - k*sqrt(vx² + vy²)*vx
ay = ay_ext - k*sqrt(vx² + vy²)*vy
```

Diferentemente do arrasto linear, não implementei uma solução analítica geral para esse modelo. Por isso, calculo a evolução do movimento com Euler explícito.

Também implementei a detecção do impacto com interpolação do cruzamento com o solo. Um possível contato tangencial é tratado de forma aproximada, usando a aceleração local como estimativa. O modelo ainda possui um limite máximo de passos e verificações para identificar valores numéricos não finitos.

Quando as condições permitem, o código também calcula a velocidade terminal associada ao equilíbrio entre a aceleração externa e a força de arrasto quadrático.

## Análise de energia

Além de acompanhar a trajetória, quis observar como a energia mecânica se comporta em cada modelo. O simulador calcula energia cinética, potencial e mecânica.

A energia cinética é:

```text
Ec = 0.5*m*(vx² + vy²)
```

Como o programa permite uma aceleração externa constante em qualquer direção, a energia potencial utilizada é:

```text
Ep = -m*(ax*x + ay*y)
```

No caso usual da gravidade, com `ax = 0` e `ay = -g`, essa expressão se reduz a `Ep = m*g*y`.

A energia mecânica é a soma das duas:

```text
Em = Ec + Ep
```

No modelo ideal, a energia mecânica deve permanecer constante. Na validação que realizei, a maior variação foi de aproximadamente `1.14e-12 J`, compatível com erros de arredondamento de ponto flutuante.

### Energia dissipada no arrasto linear

A potência retirada do movimento pela força de arrasto é:

```text
Pd = b*(vx² + vy²)
```

Como a solução principal desse modelo é analítica, calculo a energia dissipada pelo balanço da energia mecânica:

```text
Ed(t) = Em(0) - Em(t)
```

Também integro numericamente a potência ao longo do tempo:

```text
Ed_integral(t) = integral de Pd(t) de 0 até t
```

Comparar os dois resultados permite observar o erro da integração numérica da potência. Na execução apresentada neste README, a diferença final entre eles foi de aproximadamente `2.18e-9 J`.

### Energia dissipada no arrasto quadrático

Para o arrasto quadrático, a potência dissipada é:

```text
Pd = k*m*|v|³
```

A energia dissipada é estimada pela integral numérica dessa potência:

```text
Ed(t) = integral de k*m*|v(t)|³ de 0 até t
```

Também calculo a diminuição da energia mecânica:

```text
Delta_Em(t) = Em(0) - Em(t)
```

Esses dois valores não são exatamente iguais na simulação. Como a trajetória é calculada com Euler explícito, a variação da energia mecânica também sofre influência do erro do método. A integral da potência é minha estimativa numérica da dissipação física; a diferença entre as duas medidas ajuda a acompanhar o erro energético.

## Método numérico

O método numérico utilizado nos modelos com arrasto é o **método de Euler explícito**. Escolhi começar por ele por ser simples de implementar e por deixar bem visível a ligação entre as equações diferenciais e a evolução da simulação.

Em cada passo, calculo a aceleração usando o estado atual e atualizo primeiro a velocidade e depois a posição:

```text
v_(n+1) = v_n + a_n*dt
r_(n+1) = r_n + v_n*dt
```

`dt` é o passo temporal. O método é de primeira ordem: em condições regulares, reduzir o passo tende a melhorar a aproximação, mas aumenta a quantidade de cálculos.

No arrasto linear, posso comparar Euler com a solução analítica. No arrasto quadrático, como não tenho uma solução analítica implementada para servir de referência, avaliei o comportamento numérico reduzindo o passo temporal e observando a convergência dos resultados.

O passo temporal é uma escolha numérica, não uma propriedade física do projétil. Um passo menor não significa automaticamente que qualquer simulação esteja correta, mas permite controlar melhor a aproximação dentro das limitações do método.

## Estrutura do projeto

```text
Projectile-motion-simulator/
│
├── Models/
│   ├── ideal.py
│   ├── linear_drag.py
│   ├── quadratic_drag.py
│   └── validation.py
│
├── Comparisons/
│   └── Comparison.py
│
├── Results/
│   ├── Comparisons/
│   └── Individual/
│
├── main.py
├── README.md
├── README.pt-BR.md
└── .gitignore
```

- `Models/ideal.py`: contém o modelo ideal e sua solução analítica.
- `Models/linear_drag.py`: contém o modelo de arrasto linear, a solução analítica e a comparação com Euler.
- `Models/quadratic_drag.py`: contém o modelo de arrasto quadrático integrado numericamente.
- `Models/validation.py`: reúne funções de validação de parâmetros utilizadas pelos modelos.
- `Comparisons/Comparison.py`: executa os três modelos com parâmetros predefinidos, imprime tabelas e gera gráficos comparativos.
- `main.py`: permite escolher e executar um modelo pelo terminal.
- `Results/`: reúne os gráficos salvos das simulações individuais e das comparações.

## Instalação

O projeto utiliza Python e as bibliotecas NumPy, Matplotlib, SciPy e Pandas.

Na pasta do projeto, crie e ative um ambiente virtual.

**Windows (PowerShell):**

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install numpy matplotlib scipy pandas
```

**Linux / macOS:**

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install numpy matplotlib scipy pandas
```

Ainda não incluí um arquivo de dependências com versões fixadas. Os comandos acima instalam as bibliotecas necessárias, mas não garantem que as versões sejam idênticas às usadas no desenvolvimento.

## Como executar

### Executar um modelo individual

Na raiz do projeto, rode:

```bash
python main.py
```

O programa apresenta um menu com os três modelos. Depois de escolher, basta informar as condições iniciais e os parâmetros solicitados. Para o arrasto linear, é necessário informar `b`; para o quadrático, `Cd`, `A` e `rho`.

A interface utiliza `dt = 0.00005 s` como passo temporal padrão nos modelos numéricos com arrasto. O modelo ideal é analítico e não depende desse passo para calcular o movimento.

### Comparar os três modelos

Para executar a comparação, rode:

```bash
python Comparisons/Comparison.py
```

O arquivo utiliza um conjunto de parâmetros definido diretamente no código, executa os três modelos, imprime tabelas comparativas e abre cinco gráficos:

1. Trajetória dos projéteis;
2. Velocidade horizontal ao longo do tempo;
3. Velocidade vertical ao longo do tempo;
4. Energia mecânica ao longo do tempo;
5. Energia dissipada ao longo do tempo, para os modelos com arrasto.

Os parâmetros da comparação podem ser alterados no início de `Comparisons/Comparison.py`.

**Um detalhe sobre o gráfico de energia dissipada:** no código atual, a curva do arrasto linear usa a energia calculada pelo balanço mecânico (`energia_dissipada`), enquanto a curva do arrasto quadrático usa a integral acumulada da potência sob essa mesma chave. A tabela, por sua vez, utiliza `energia_dissipada_total`, que corresponde ao valor final da integral da potência nos dois modelos com arrasto. Portanto, as curvas do gráfico não usam exatamente o mesmo estimador, embora a tabela compare a dissipação pela integral da potência nos dois casos.

## Uma comparação que realizei

Para comparar os modelos linear e quadrático em condições iniciais semelhantes, escolhi parâmetros que tornam os módulos das forças de arrasto praticamente iguais no instante inicial.

Usei os seguintes valores:

| Parâmetro | Valor |
|---|---:|
| Velocidade inicial horizontal (`Vx`) | 30 m/s |
| Velocidade inicial vertical (`Vy`) | 40 m/s |
| Aceleração horizontal (`ax`) | 0 m/s² |
| Aceleração vertical (`ay`) | -9,81 m/s² |
| Posição inicial (`x0`, `y0`) | (0, 0) m |
| Massa (`m`) | 1 kg |
| Arrasto linear (`b`) | 0,144 kg/s |
| Arrasto quadrático (`Cd`) | 0,47 |
| Área frontal (`A`) | 0,01 m² |
| Densidade do fluido (`rho`) | 1,225 kg/m³ |
| Passo temporal (`dt`) | 0,00001 s |

A velocidade inicial resultante é `sqrt(30² + 40²) = 50 m/s`. Com isso, as forças iniciais ficam:

```text
Arrasto linear:      Fd = 0.144*50 = 7.2 N
Arrasto quadrático:  Fd = 0.5*1.225*0.47*0.01*50² = 7.196875 N
```

A diferença entre os módulos é de aproximadamente 0,043%. Fiz essa escolha para começar a comparação com forças de resistência praticamente iguais. Isso não significa que os modelos sejam equivalentes durante todo o movimento: no modelo linear, a força depende de `|v|`; no quadrático, depende de `|v|²`. E é justamente isso que eu queria ver, a diferença de comportamento dos modelos ao longo do tempo.

### Resultados

Estes foram os resultados da execução com os parâmetros acima. Os valores estão arredondados para três casas decimais.

| Grandeza | Ideal | Arrasto linear | Arrasto quadrático |
|---|---:|---:|---:|
| Tempo de voo (s) | 8,155 | 6,999 | 7,135 |
| Alcance (m) | 244,648 | 132,289 | 157,450 |
| Altura máxima (m) | 81,549 | 59,237 | 62,672 |
| Velocidade horizontal no impacto (m/s) | 30,000 | 10,950 | 16,403 |
| Velocidade vertical no impacto (m/s) | -40,000 | -28,658 | -31,472 |
| Módulo da velocidade no impacto (m/s) | 50,000 | 30,679 | 35,490 |
| Energia total dissipada (J) | 0 | 779,402 | 620,219 |

Nessa simulação, os dois modelos com resistência do ar apresentaram menor alcance, altura máxima e velocidade de impacto do que o modelo ideal. Também achei interessante observar que, mesmo começando com forças de arrasto praticamente iguais, os modelos linear e quadrático produziram trajetórias diferentes. Isso aparece porque a força de resistência muda de maneira diferente conforme a velocidade varia.

### O que observei na análise de energia

No modelo ideal, a maior variação da energia mecânica foi de aproximadamente `1.14e-12 J`, um valor muito pequeno, o que acredito ser uma boa precisão numérica do computador.

No arrasto linear, comparei a energia dissipada pelo balanço mecânico com a integral numérica da potência:

- Balanço da energia mecânica: aproximadamente `779.4022453146 J`;
- Integral da potência: aproximadamente `779.4022453167 J`;
- Diferença final: aproximadamente `2.18e-9 J`.

No arrasto quadrático, obtive:

- Diminuição da energia mecânica calculada pela trajetória de Euler: aproximadamente `620.216254 J`;
- Integral da potência de arrasto: aproximadamente `620.218989 J`.

A diferença é pequena, mas não deve ser ignorada. A trajetória do modelo quadrático é aproximada por Euler, então a variação da energia mecânica também carrega o erro de integração. A integral da potência é outra estimativa numérica e possui seu próprio erro de quadratura.

## Como verifiquei os resultados

Durante o desenvolvimento, fiz verificações separadas para cada modelo e depois executei a comparação integrada.

- **Modelo ideal:** verifiquei a conservação da energia mecânica e comparei os resultados numéricos com as expressões analíticas.
- **Arrasto linear:** comparei posição e velocidade calculadas por Euler com a solução analítica. Também comparei a energia dissipada pelo balanço mecânico com a integral da potência.
- **Arrasto quadrático:** testei situações de impacto imediato, lançamento a partir do solo, lançamento de uma altura inicial positiva, ausência de impacto e arrasto nulo.
- **Convergência do arrasto quadrático:** reduzi o passo temporal em diferentes execuções. O tempo de impacto, a altura máxima, o alcance e a discrepância energética apresentaram a tendência de convergência esperada para Euler explícito.
- **Integração:** executei os três modelos pelo script de comparação e percorri as três opções do menu do `main.py`.

Essas verificações mostram que a implementação se comporta de maneira coerente nos casos testados. Não significam que o modelo seja exato para qualquer parâmetro ou que tenha sido validado experimentalmente.

## Limitações que reconheço

O simulador tem um escopo intencionalmente simples. Algumas coisas que não estão modeladas:

- movimento em três dimensões;
- variação da massa do projétil;
- aceleração externa variável;
- vento, sustentação, empuxo e efeito Magnus;
- mudança da área frontal ou da orientação do projétil;
- variação da densidade do fluido;
- interação com obstáculos ou superfícies diferentes do solo horizontal.

Além disso, Euler explícito é um método de primeira ordem e sua precisão depende do passo temporal. A localização do impacto por interpolação também é uma aproximação; no caso de contato tangencial, o tratamento implementado é ainda mais aproximado. Por fim, a integração da potência dissipada possui erro numérico próprio.

O objetivo deste projeto é estudar modelos e métodos numéricos, não substituir um simulador aerodinâmico de alta fidelidade nem resultados experimentais.

## Ideias para o futuro

Algumas ideias que poderiam virar projetos ou melhorias em outra etapa:

- comparar Euler com métodos de ordem superior, como Runge–Kutta;
- estudar outros modelos de força, como vento e sustentação;
- estender o movimento para três dimensões;
- fazer análises mais sistemáticas de sensibilidade dos parâmetros e erro numérico;
- melhorar a exportação dos resultados e a visualização;
- comparar as simulações com dados experimentais.

Não implementei essas ideias nesta versão. Preferi manter o foco nos três modelos atuais, entender suas diferenças, verificar os resultados e concluir uma primeira versão funcional.

## Por que fiz este projeto

Escolhi este projeto porque ele reúne assuntos que quero aprofundar: Física, Matemática, programação e métodos numéricos. Ao longo do desenvolvimento, precisei transformar equações em algoritmos, lidar com condições de impacto, comparar uma solução analítica com uma aproximação numérica e investigar o comportamento da energia.

Por ser meu primeiro projeto nessa área, ele também foi uma oportunidade de aprender algo além de escrever código: organizar arquivos, separar responsabilidades, testar hipóteses, reconhecer limitações e documentar o que foi feito. Ainda há muitas coisas que podem ser estudadas e melhoradas, mas considero importante concluir uma versão com escopo definido e resultados que eu consiga explicar.