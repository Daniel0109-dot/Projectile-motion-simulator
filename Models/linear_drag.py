import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.integrate import cumulative_trapezoid

def simular_lancamento_arrasto_linear(
    Vx, Vy, ax, ay, Sx_0, Sy_0, b, m, dt, mostrar_graficos
):
    from Models.validation import (
        validar_parametros_finitos,
        validar_parametros_positivos
    )

    validar_parametros_finitos(
        Vx=Vx,
        Vy=Vy,
        ax=ax,
        ay=ay,
        Sx_0=Sx_0,
        Sy_0=Sy_0,
        b=b,
        m=m,
        dt=dt
    )

    validar_parametros_positivos(
        b=b,
        m=m,
        dt=dt
    )

    if Sy_0 < 0:
        raise ValueError(
            "A altura inicial não pode ser negativa."
        )

    # Parâmetros numéricos

    V_terminal = (m*ay)/b
    vx_0 = Vx
    vy_0 = Vy
    S_y_inicial = Sy_0
    S_x_inicial = Sx_0
    V_x_inicial = vx_0
    V_y_inicial = vy_0

    def posicao_vertical_analitica(t):
        S_y_analitica = Sy_0 + (m/b) * (V_y_inicial - (m*ay/b)) * (1 - np.exp(-(b/m)*t)) + (m*ay/b)*t
        return S_y_analitica

    # Determinação da existência de impacto

    t_inferior = 0
    impacto_resolvido = False

    if Sy_0 == 0:

        if V_y_inicial < 0 or (V_y_inicial == 0 and ay <= 0):

            # O projétil já está em contato com o solo.
            t_impacto = 0
            impacto_resolvido = True

        elif ay >= 0:

            raise ValueError(
                "O projétil não retornará ao solo para essas condições."
            )

        else:

            # Lançamento para cima com aceleração vertical negativa.
            # A busca começa no ponto de altura máxima.

            t_inferior = (m/b) * np.log(
                (V_y_inicial - V_terminal) / (-V_terminal)
            )

    else:

        if ay == 0:

            S_y_limite = Sy_0 + (m * V_y_inicial) / b

            if V_y_inicial >= 0 or S_y_limite >= 0:

                raise ValueError(
                    "O projétil não atingirá o solo para essas condições."
                )

        elif ay > 0:

            if V_y_inicial >= 0:

                raise ValueError(
                    "O projétil não atingirá o solo para essas condições."
                )

            # Instante de posição vertical mínima.

            t_minimo = (m/b) * np.log(
                1 - (b * V_y_inicial) / (m * ay)
            )

            S_y_minimo = posicao_vertical_analitica(t_minimo)

            # Tolerância numérica para identificar a tangência.

            escala_posicao = max(
                1.0,
                abs(Sy_0),
                abs((m/b) * V_y_inicial),
                abs(V_terminal * t_minimo)
            )

            tolerancia = 1e-10 * escala_posicao

            if S_y_minimo > tolerancia:

                raise ValueError(
                    "O projétil não atingirá o solo para essas condições."
                )

            elif S_y_minimo >= -tolerancia:

                # Tangência: o projétil toca o solo no ponto mínimo.

                t_impacto = t_minimo
                impacto_resolvido = True

            else:

                # A posição mínima é negativa.
                # O primeiro impacto está entre 0 e t_minimo.

                t_impacto = brentq(
                    posicao_vertical_analitica,
                    0,
                    t_minimo
                )

                impacto_resolvido = True


    # Busca numérica por duplicação do intervalo.
    # Utilizada nos casos em que a posição eventualmente
    # tende a valores negativos.

    if not impacto_resolvido:

        t_superior = max(1.0, 2 * t_inferior)

        while posicao_vertical_analitica(t_superior) >= 0:

            t_superior *= 2

        t_impacto = brentq(
            posicao_vertical_analitica,
            t_inferior,
            t_superior
        )

    # O cálculo de numero_passos continua aqui, fora do novo if.

    numero_passos = int(np.ceil(t_impacto / dt))

    if numero_passos == 0:
        tempo = np.array([0.0])

    else:
        tempo = np.linspace(0, t_impacto, numero_passos + 1)
        dt = tempo[1] - tempo[0]

    print("Tempo de impacto: ", t_impacto)
    print("Número de passos: ", numero_passos)
    print("Passo temporal: ", dt)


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
        a_x = -b/m * vx_0 + ax
        a_y = ay - (b/m) * vy_0
        vx_0 = vx_0 + a_x * dt
        vy_0 = vy_0 + a_y * dt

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

    S_x_analitica = S_x_inicial + (m/b) * (V_x_inicial - m*ax/b) * (1 - np.exp(-(b/m)*tempo)) + m*ax/b*tempo
    S_y_analitica = S_y_inicial + (m/b) * (V_y_inicial - (m*ay/b)) * (1 - np.exp(-(b/m)*tempo)) + (m*ay/b)*tempo
    V_x_analitica = (V_x_inicial - (m*ax/b)) * np.exp(-(b/m)*tempo) + (m*ax/b)
    V_y_analitica = (V_y_inicial - (m*ay/b)) * np.exp(-(b/m)*tempo) + (m*ay/b)
    V_resultante = np.sqrt(V_x_analitica**2 + V_y_analitica**2)

    altura_maxima = np.max(S_y_analitica)
    alcance_analitico = S_x_analitica[-1] - S_x_inicial
    V_impacto = V_resultante[-1]
    V_x_impacto = V_x_analitica[-1]
    V_y_impacto = V_y_analitica[-1]    

    # Cálculos de Energia do Sistema

    E_cinética = m*(V_resultante**2)/2
    E_potencial = -m*(ax*S_x_analitica + ay*S_y_analitica)
    E_mecânica = E_cinética + E_potencial
    E_dissipada = E_mecânica[0] - E_mecânica
    P_dissipada = b * (V_x_analitica**2 + V_y_analitica**2)
    E_dissipada_integral = cumulative_trapezoid(P_dissipada, tempo, initial= 0)
    E_dissipada_total = E_dissipada_integral[-1]
    
    # Identificar interseções Ec = Ep

    diferenca = E_cinética - E_potencial

    indices_cruzamento = np.where(
        diferenca[:-1] * diferenca[1:] < 0
    )[0]

    indices_exatos = np.where(diferenca == 0)[0]

    t_intersecção = np.concatenate((
        tempo[indices_cruzamento]
        - diferenca[indices_cruzamento] *
        (tempo[indices_cruzamento + 1] - tempo[indices_cruzamento]) /
        (diferenca[indices_cruzamento + 1] - diferenca[indices_cruzamento]),

        tempo[indices_exatos]
    ))

    E_intersecção = np.interp(
        t_intersecção,
        tempo,
        E_cinética
)

    print("Posição final - Método de Euler: ", S_x[-1], S_y[-1])
    print("Posição final analítica: ", S_x_analitica[-1], S_y_analitica[-1])
    print("Velocidade final (x) - Método de Euler: ", V_x[-1]) # pelo método de Euler
    print("Velocidade final (y) - Método de Euler: ", V_y[-1]) # pelo método de Euler
    print("Velocidade final (x) analítica: ", V_x_analitica[-1]) # pela solução analítica
    print("Velocidade final (y) analítica: ", V_y_analitica[-1]) # pela solução analítica
    print("Velocidade Terminal em Y: ", V_terminal)
    print("Altura máxima (m): ", altura_maxima)
    print("Energia cinética: ", E_cinética)
    print("Energia Potencial: ", E_potencial)
    print("Energia Mecânica: ", E_mecânica)
    print("Potência Dissipada: ", P_dissipada)
    print("Energia Dissipada: ", E_dissipada)
    print("Energia Dissipada - Integral: ", E_dissipada_integral)
    if ax == 0:
        Limite_Horizontal = S_x_inicial + m*V_x_inicial/b
        print("Limite Horizontal: ", Limite_Horizontal)

    # Analisando as diferenças entre os métodos

    Erro_Vertical = np.abs((S_y) - (S_y_analitica))
    Erro_Horizontal = np.abs((S_x) - (S_x_analitica))
    Erro_integracao_energia = np.abs(E_dissipada - E_dissipada_integral)

    print("Energia dissipada pelo balanço energético: ", E_dissipada[-1])
    print("Energia dissipada pela integração: ", E_dissipada_integral[-1])
    print("Diferença final: ", Erro_integracao_energia[-1])
    print("Maior diferença durante a trajetória: ", np.max(Erro_integracao_energia))
    print("Diferença na posição final (x): ", abs(S_x[-1] - S_x_analitica[-1]))
    print("Diferença na posição final (y): ", abs(S_y[-1] - S_y_analitica[-1]))
    print("Diferença na velocidade final (x): ", abs(V_x[-1] - V_x_analitica[-1]))
    print("Diferença na velocidade final (y): ", abs(V_y[-1] - V_y_analitica[-1]))
    print("Maior diferença entre métodos na posição: ", np.max(Erro_Horizontal), np.max(Erro_Vertical))
    print("Maior diferença entre métodos na velocidade Horizontal final: ", np.max(np.abs((V_x) - (V_x_analitica))))
    print("Maior diferença entre métodos na velocidade Vertical final: ", np.max(np.abs((V_y) - (V_y_analitica))))


    # Plotando os resultados(Posição, acumulo de erros entre os métodos, etc.)
   
    if mostrar_graficos:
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
        plt.plot(tempo, E_potencial, label = "Energia Potencial")
        plt.plot(tempo, E_mecânica, label = "Energia Mecânica")
        plt.plot(tempo, E_dissipada, label = "Energia Dissipada")
        plt.plot(tempo, E_dissipada_integral, label="Energia Dissipada - Integral")
        plt.scatter(t_intersecção,E_intersecção, color="black", zorder=5, label="Interseção Ec = Ep")
        plt.legend()
        plt.grid()
        plt.show()


    resultados = {
    "tempo": tempo,
    "posicao_x": S_x_analitica,
    "posicao_y": S_y_analitica,
    "velocidade_x": V_x_analitica,
    "velocidade_y": V_y_analitica,
    "energia_cinetica": E_cinética,
    "energia_potencial": E_potencial,
    "energia_mecanica": E_mecânica,
    "energia_dissipada": E_dissipada,
    "energia_dissipada_total": E_dissipada_total,
    "tempo_impacto": t_impacto,
    "alcance": alcance_analitico,
    "altura_maxima": altura_maxima,
    "velocidade_impacto": V_impacto,
    "velocidade_x_impacto": V_x_impacto,
    "velocidade_y_impacto": V_y_impacto,
    "energia_dissipada_integral": E_dissipada_integral}
    
    return resultados