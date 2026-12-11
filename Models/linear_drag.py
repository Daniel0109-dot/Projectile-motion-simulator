import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq

def simular_lancamento_arrasto_linear(
    V0, ângulo, g, Sx_0, Sy_0, b, m, dt
):
    # Parâmetros numéricos

    V_terminal = -(m*g)/b
    vx_0 = V0 * np.cos(np.radians(ângulo))
    vy_0 = V0 * np.sin(np.radians(ângulo))
    Limite_Horizontal = Sx_0 + m*vx_0/b

    def posicao_vertical_analitica(t):
        S_y_analitica = Sy_0 + (m/b) * (vy_0 + (m*g/b)) * (1 - np.exp(-(b/m)*t)) - (m*g/b)*t
        return S_y_analitica

    t_superior = 1

    while posicao_vertical_analitica(t_superior) > 0:
        t_superior *= 2

    t_inferior = 0

    if Sy_0 == 0 and vy_0 > 0:
        t_inferior = (m/b) * np.log(1 + (b*vy_0)/(m*g))

    t_impacto = brentq(
        posicao_vertical_analitica,
        t_inferior,
        t_superior
    )



    numero_passos = int(np.ceil(t_impacto / dt))

    tempo = np.linspace(0, t_impacto, numero_passos + 1)

    dt = tempo[1] - tempo[0]

    print("Tempo de impacto: ", t_impacto)
    print("Número de passos: ", numero_passos)
    print("Passo temporal: ", dt)

    S_y_inicial = Sy_0
    S_x_inicial = Sx_0
    V_x_inicial = vx_0
    V_y_inicial = vy_0


    # Método de Euler Explícito para resolver o sistema de equações diferenciais

    S_x = [Sx_0]
    S_y = [Sy_0]
    V_x = [vx_0]
    V_y = [vy_0]

    for i in range(numero_passos):

        # Atualização das posições
        Sx_0 = Sx_0 + vx_0 * dt
        Sy_0 = Sy_0 + vy_0 * dt

        # Atualização das velocidades
        ax = -b/m * vx_0
        ay = -g - (b/m) * vy_0
        vx_0 = vx_0 + ax * dt
        vy_0 = vy_0 + ay * dt

        # Armazenamento dos resultados

        S_x.append(Sx_0)
        S_y.append(Sy_0)
        V_x.append(vx_0)
        V_y.append(vy_0)

    # Trasndormando listas em arrays para facilitar a manipulação

    S_x = np.array(S_x)
    S_y = np.array(S_y)
    V_x = np.array(V_x)
    V_y = np.array(V_y)

    # Solução analítica para comparação 

    S_x_analitica = S_x_inicial + (m/b) * V_x_inicial * (1 - np.exp(-(b/m)*tempo))
    S_y_analitica = S_y_inicial + (m/b) * (V_y_inicial + (m*g/b)) * (1 - np.exp(-(b/m)*tempo)) - (m*g/b)*tempo
    V_x_analitica = V_x_inicial * np.exp(-(b/m)*tempo)
    V_y_analitica = (V_y_inicial + (m*g/b)) * np.exp(-(b/m)*tempo) - (m*g/b)
    V_resultante = np.sqrt(V_x_analitica**2 + V_y_analitica**2)


    E_cinética = m*(V_resultante**2)/2
    Ep_gravitacional = m*g*S_y_analitica
    E_mecânica = E_cinética + Ep_gravitacional
    E_dissipada = E_mecânica[0] - E_mecânica
    diferenca = E_cinética - Ep_gravitacional
    Intersecção = np.where(diferenca[:-1] * diferenca[1:] < 0)[0]
    t_intersecção = tempo[Intersecção]
    E_intersecção = E_cinética[Intersecção]

    print("Posição final - Método de Euler: ", S_x[-1], S_y[-1])
    print("Posição final analítica: ", S_x_analitica[-1], S_y_analitica[-1])
    print("Velocidade final (x) - Método de Euler: ", V_x[-1]) # pelo método de Euler
    print("Velocidade final (y) - Método de Euler: ", V_y[-1]) # pelo método de Euler
    print("Velocidade final (x) analítica: ", V_x_analitica[-1]) # pela solução analítica
    print("Velocidade final (y) analítica: ", V_y_analitica[-1]) # pela solução analítica
    print("Velocidade Terminal em Y: ", V_terminal)
    print("Limite Horizontal: ", Limite_Horizontal)
    print("Energia cinética: ", E_cinética)
    print("Energia Potencial Gravitacional: ", Ep_gravitacional)
    print("Energia Mecânica: ", E_mecânica)
    print("Energia Dissipada: ", E_dissipada)
    
    # Analisando as diferenças entre os métodos


    Erro_Vertical = np.abs((S_y) - (S_y_analitica))
    Erro_Horizontal = np.abs((S_x) - (S_x_analitica))

    print("Diferença na posição final (x): ", abs(S_x[-1] - S_x_analitica[-1]))
    print("Diferença na posição final (y): ", abs(S_y[-1] - S_y_analitica[-1]))
    print("Diferença na velocidade final (x): ", abs(V_x[-1] - V_x_analitica[-1]))
    print("Diferença na velocidade final (y): ", abs(V_y[-1] - V_y_analitica[-1]))
    print("Maior diferença entre métodos na posição: ", np.max(Erro_Horizontal), np.max(Erro_Vertical))
    print("Maior diferença entre métodos na velocidade Horizontal final: ", np.max(np.abs((V_x) - (V_x_analitica))))
    print("Maior diferença entre métodos na velocidade Vertical final: ", np.max(np.abs((V_y) - (V_y_analitica))))

    # Plotando os resultados(Posição, acumulo de erros entre os métodos, etc.)

    plt.figure(1, figsize=(10, 6))
    plt.xlabel("Posição Horizontal (m)")
    plt.ylabel("Posição Vertical (m)")
    plt.title("Trajetória do Projétil com Arrasto Linear")
    plt.plot(S_x, S_y, label="Método de Euler", linestyle='dashed', color = "red", linewidth=2)
    plt.plot(S_x_analitica, S_y_analitica, label="Solução Analítica", color = "green", linewidth=1.5)
    plt.legend()
    plt.grid()
    plt.show()


    plt.figure(2, figsize=(10, 6))
    plt.xlabel("Tempo (s)")
    plt.ylabel("Posição(m)")
    plt.title("Componentes da posição ao longo do tempo")
    plt.plot(tempo, S_y, label="Vertical - Euler", linestyle='dashed', color = "red", linewidth=2)
    plt.plot(tempo, S_x, label="Horizontal - Euler", linestyle='dashed', color = "blue", linewidth=2)
    plt.plot(tempo, S_y_analitica, label="Vertical - Analítica", color = "green", linewidth=1.5)
    plt.plot(tempo, S_x_analitica, label="Horizontal - Analítica", color = "orange", linewidth=1.5)
    plt.legend()
    plt.grid()
    plt.show()

    plt.figure(3, figsize=(10, 6))
    plt.xlabel("Tempo (s)")
    plt.ylabel("Velocidade Horizontal (m/s)")
    plt.title("Velocidade Horizontal ao longo do tempo")
    plt.plot(tempo, V_x, label="Método de Euler", linestyle='dashed', color = "red", linewidth=2)
    plt.plot(tempo, V_x_analitica, label="Solução Analítica", color = "green", linewidth=1.5)
    plt.legend()
    plt.grid()
    plt.show()    

    plt.figure(4, figsize=(10, 6))
    plt.xlabel("Tempo (s)")
    plt.ylabel("Velocidade Vertical (m/s)")
    plt.title("Velocidade Vertical ao longo do tempo")
    plt.plot(tempo, V_y, label="Método de Euler", linestyle='dashed', color = "red", linewidth=2)
    plt.plot(tempo, V_y_analitica, label="Solução Analítica", color = "green", linewidth=1.5)
    plt.legend()
    plt.grid()
    plt.show()

    plt.figure(5, figsize=(10, 6))
    plt.xlabel("Tempo (s)")
    plt.ylabel("Erro da posição entre métodos (m)")
    plt.title("Componentes Vertical e Horizontal do Erro entre métodos")
    plt.plot(tempo, Erro_Vertical, label = "Erro Vertical ao longo do tempo")
    plt.plot(tempo, Erro_Horizontal, label = "Erro Horizontal ao longo do tempo")
    plt.legend()
    plt.grid()
    plt.show()


    plt.figure(6, figsize=(10, 6))
    plt.xlabel("Tempo (s)")
    plt.ylabel("Energia (J)")
    plt.title("Energia do projétil ao longo do tempo")
    plt.plot(tempo, E_cinética, label = "Energia Cinética")
    plt.plot(tempo, Ep_gravitacional, label = "Energia Potencial Gravitacional")
    plt.plot(tempo, E_mecânica, label = "Energia Mecânica")
    plt.plot(tempo, E_dissipada, label = "Energia Dissipada")
    plt.scatter(t_intersecção,E_intersecção, color="black", zorder=5, label="Interseção Ec = Ep")
    plt.legend()
    plt.grid()
    plt.show()