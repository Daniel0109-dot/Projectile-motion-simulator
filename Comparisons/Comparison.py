import sys
from pathlib import Path

RAIZ_PROJETO = Path(__file__).resolve().parents[1]

sys.path.insert(0, str(RAIZ_PROJETO))
import matplotlib.pyplot as plt
from Models.ideal import simular_lancamento_ideal
from Models.linear_drag import simular_lancamento_arrasto_linear
from Models.quadratic_drag import simular_lancamento_quadratico
import pandas as pd

# Dados Padrão para comparação

Vx = 30
Vy = 40
ax = 0
ay = -9.81
Sx_0 = 0
Sy_0 = 0

m = 1
b = 0.144

C_d = 0.47
A_f = 0.01
p = 1.225

dt = 0.00001

# Chamar os modelos usando os dados padrão

resultados_ideal = simular_lancamento_ideal(Vx, Vy, ax, ay, Sx_0, Sy_0, m, mostrar_graficos = False)
resultados_linear = simular_lancamento_arrasto_linear(Vx, Vy, ax, ay, Sx_0, Sy_0, b, m, dt, mostrar_graficos = False)
resultados_quadratico = simular_lancamento_quadratico(Vx, Vy, ax, ay, Sx_0, Sy_0, C_d, m, A_f, p, dt, mostrar_graficos = False)

modelos = {
    "Ideal": resultados_ideal,
    "Arrasto Linear": resultados_linear,
    "Arrasto Quadrático": resultados_quadratico
}

# Mostrar comparações de Resultados


comparacoes = {
    "Resultados do lançamento": {
        "Tempo de voo (s)": "tempo_impacto",
        "Alcance (m)": "alcance",
        "Altura máxima (m)": "altura_maxima"
    },

    "Velocidade no impacto": {
        "Velocidade horizontal - Vx (m/s)": "velocidade_x_impacto",
        "Velocidade vertical - Vy (m/s)": "velocidade_y_impacto",
        "Módulo da velocidade (m/s)": "velocidade_impacto"
    },

    "Energia": {
        "Energia dissipada (J)": "energia_dissipada_total"
    }
}

for grupo, grandezas in comparacoes.items():

    dados_tabela = {}

    for modelo, resultados in modelos.items():

        dados_tabela[modelo] = {}

        for nome, chave in grandezas.items():
            dados_tabela[modelo][nome] = resultados[chave]

    tabela = pd.DataFrame(dados_tabela)

    print("\n" + "═" * 90)
    print(grupo.upper().center(90))
    print("═" * 90)

    print(
        tabela.to_string(
            float_format=lambda valor: f"{valor:,.3f}".replace(",", "X").replace(".", ",").replace("X", "."),
            col_space=18,
            justify="right"
        )
    )

print("\n" + "═" * 90)



plt.figure(1)
plt.xlabel("Posição Horizontal (m)")
plt.ylabel("Posição Vertical (m)")
plt.title("Trajetória do projétil")
plt.plot(resultados_ideal["posicao_x"], resultados_ideal["posicao_y"], label = "Modelo Ideal")
plt.plot(resultados_linear["posicao_x"], resultados_linear["posicao_y"], label = "Modelo de Arrasto Linear")
plt.plot(resultados_quadratico["posicao_x"], resultados_quadratico["posicao_y"], label = "Modelo de Arrasto Quadrático")
plt.grid()
plt.legend()

plt.figure(2)
plt.xlabel("Tempo (s)")
plt.ylabel("Velocidade Horizontal (m/s)")
plt.title("Velocidade Horizontal ao longo do tempo")
plt.plot(resultados_ideal["tempo"], resultados_ideal["velocidade_x"], label = "Modelo Ideal")
plt.plot(resultados_linear["tempo"], resultados_linear["velocidade_x"], label = "Modelo de Arrasto Linear")
plt.plot(resultados_quadratico["tempo"], resultados_quadratico["velocidade_x"], label = "Modelo de Arrasto Quadrático")
plt.grid()
plt.legend()

plt.figure(3)
plt.xlabel("Tempo (s)")
plt.ylabel("Velocidade Vertical (m/s)")
plt.title("Velocidade Vertical ao longo do tempo")
plt.plot(resultados_ideal["tempo"], resultados_ideal["velocidade_y"], label = "Modelo Ideal")
plt.plot(resultados_linear["tempo"], resultados_linear["velocidade_y"], label = "Modelo de Arrasto Linear")
plt.plot(resultados_quadratico["tempo"], resultados_quadratico["velocidade_y"], label = "Modelo de Arrasto Quadrático")
plt.grid()
plt.legend()

plt.figure(4)
plt.xlabel("Tempo (s)")
plt.ylabel("Energia Mecânica (J)")
plt.title("Energia Mecânica ao longo do tempo")
for nome, resultado in modelos.items():
    plt.plot(resultado["tempo"], resultado["energia_mecanica"], label=f"Modelo {nome}")
plt.grid()
plt.legend()

plt.figure(5)
plt.xlabel("Tempo (s)")
plt.ylabel("Energia Dissipada (J)")
plt.title("Energia Dissipada ao longo do tempo")
plt.plot(resultados_linear["tempo"], resultados_linear["energia_dissipada"], label = "Modelo de Arrasto Linear")
plt.plot(resultados_quadratico["tempo"], resultados_quadratico["energia_dissipada"], label = "Modelo de Arrasto Quadrático")
plt.grid()
plt.legend()
plt.tight_layout()
plt.show()