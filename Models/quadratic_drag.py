import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import cumulative_trapezoid

# Parâmetros do Lançamento Oblíquo

def simular_lancamento_quadratico(Vx, Vy,  ax, ay, Sx_0, Sy_0, C_d, m, A_f, p, dt, mostrar_graficos):

# Validação dos parâmetros

    parametros = [
        Vx, Vy, ax, ay, Sx_0, Sy_0,
        C_d, m, A_f, p, dt
    ]

    if not np.all(np.isfinite(parametros)):
        raise ValueError("Todos os parâmetros devem ser números finitos.")

    if m <= 0:
        raise ValueError("A massa deve ser maior que zero.")

    if C_d < 0 or A_f < 0 or p < 0:
        raise ValueError("Cd, área frontal e densidade não podem ser negativos.")

    if dt <= 0:
        raise ValueError("O intervalo de tempo deve ser maior que zero.")

    if Sy_0 < 0:
        raise ValueError("A posição vertical inicial não pode estar abaixo do solo.")

    # Coeficiente de arrasto

    k = p * C_d * A_f / (2 * m)

    # Estado inicial

    vx_0 = Vx
    vy_0 = Vy

    S_x_inicial = Sx_0

    S_x = [Sx_0]
    S_y = [Sy_0]
    V_x = [vx_0]
    V_y = [vy_0]
    tempo = [0.0]
    
    # Controle de impacto imediato

    impacto_imediato = (
        Sy_0 == 0 and
        (vy_0 < 0 or (vy_0 == 0 and ay <= 0))
    )

    # Verificação de ausência previsível de impacto

    if (vy_0 >= 0 and ay >= 0 and (Sy_0 > 0 or vy_0 > 0 or ay > 0)):
        raise RuntimeError(
        "Não há impacto previsto: o projétil não retorna ao solo "
        "nas condições iniciais fornecidas."
    )

    # Limite de segurança

    max_passos = 10_000_000
    passos = 0

    # Integração numérica

    while not impacto_imediato:

        if passos >= max_passos:
            raise RuntimeError(
                "Limite de passos atingido sem detectar impacto. "
                "A simulação foi interrompida."
            )

        # Estado anterior

        x_anterior = Sx_0
        y_anterior = Sy_0
        vx_anterior = vx_0
        vy_anterior = vy_0
        t_anterior = tempo[-1]

        # Aceleração no estado atual

        V_resultante = np.sqrt(vx_0**2 + vy_0**2)

        a_x = ax - k * V_resultante * vx_0
        a_y = ay - k * V_resultante * vy_0

        # Atualização de Euler explícito

        Sx_0 = Sx_0 + vx_0 * dt
        Sy_0 = Sy_0 + vy_0 * dt

        vx_0 = vx_0 + a_x * dt
        vy_0 = vy_0 + a_y * dt

        t_novo = t_anterior + dt

        # Verificação de valores não finitos

        if not np.all(np.isfinite([Sx_0, Sy_0, vx_0, vy_0, t_novo])):
            raise FloatingPointError(
                "A simulação produziu valores não finitos. "
                "Verifique os parâmetros e o intervalo de integração."
            )

        # Caso 1: cruzamento normal do solo

        if y_anterior > 0 and Sy_0 <= 0:

            alpha = y_anterior / (y_anterior - Sy_0)

            t_impacto = t_anterior + alpha * dt
            x_impacto = x_anterior + alpha * (Sx_0 - x_anterior)

            vx_impacto = vx_anterior + alpha * (vx_0 - vx_anterior)
            vy_impacto = vy_anterior + alpha * (vy_0 - vy_anterior)

            S_x.append(x_impacto)
            S_y.append(0.0)
            V_x.append(vx_impacto)
            V_y.append(vy_impacto)
            tempo.append(t_impacto)

            break

        # Caso 2: possível contato tangencial

        if vy_anterior < 0 and vy_0 >= 0 and a_y > 0:

            tau_min = -vy_anterior / a_y

            y_min = (
                y_anterior
                + vy_anterior * tau_min
                + 0.5 * a_y * tau_min**2
            )

            tolerancia_y = 1e-12 * max(
                1.0,
                abs(y_anterior),
                abs(vy_anterior * dt),
                abs(a_y * dt**2)
            )

            if y_min <= tolerancia_y:

                # Se houve cruzamento, calculamos a primeira raiz.
                # Se houve tangência, usamos o instante do mínimo.

                if y_min < -tolerancia_y:

                    discriminante = (
                        vy_anterior**2
                        - 2 * a_y * y_anterior
                    )

                    tau_impacto = (
                        -vy_anterior - np.sqrt(discriminante)
                    ) / a_y

                else:
                    tau_impacto = tau_min


                t_impacto = t_anterior + tau_impacto

                x_impacto = (x_anterior + vx_anterior * tau_impacto + 0.5 * a_x * tau_impacto**2)

                vx_impacto = vx_anterior + a_x * tau_impacto
                vy_impacto = vy_anterior + a_y * tau_impacto

                S_x.append(x_impacto)
                S_y.append(0.0)
                V_x.append(vx_impacto)
                V_y.append(vy_impacto)
                tempo.append(t_impacto)

                break

        # Armazenamento dos resultados do passo

        S_x.append(Sx_0)
        S_y.append(Sy_0)
        V_x.append(vx_0)
        V_y.append(vy_0)
        tempo.append(t_novo)

        passos += 1

    # Conversão para arrays NumPy

    S_x = np.array(S_x)
    S_y = np.array(S_y)
    V_x = np.array(V_x)
    V_y = np.array(V_y)
    tempo = np.array(tempo)

    # Dados no instante de impacto

    t_impacto = tempo[-1]
    x_impacto = S_x[-1]
    vx_impacto = V_x[-1]
    vy_impacto = V_y[-1]
    V_impacto = np.sqrt(vx_impacto**2 + vy_impacto**2)

    # Cálculos conforme posições, velocidades e acelerações calculadas
    
    V_resultante = np.sqrt(V_x**2 + V_y**2)
    altura_maxima = np.max(S_y)
    alcance = S_x[-1] - S_x_inicial

    aceleracao_externa = np.sqrt(ax**2 + ay**2)

    if k > 0:

        if aceleracao_externa > 0:

            V_terminal_x = ax / np.sqrt(k * aceleracao_externa)
            V_terminal_y = ay / np.sqrt(k * aceleracao_externa)

            V_terminal = np.sqrt(V_terminal_x**2 + V_terminal_y**2)

        else:

            V_terminal_x = 0.0
            V_terminal_y = 0.0
            V_terminal = 0.0

    else:

        V_terminal_x = None
        V_terminal_y = None
        V_terminal = None
    
    # Cálculos relacionados a Energia do sistema

    E_cinética = m*(V_resultante**2)/2
    E_potencial = -m*(ax*S_x + ay*S_y)
    E_mecânica = E_cinética + E_potencial
    P_dissipada =  k*m*(V_resultante**3)
    P_arrasto = -k*m*(V_resultante**3)
    Variacao_energia_mecanica = E_mecânica[0] - E_mecânica
    E_dissipada_integral = cumulative_trapezoid(P_dissipada, tempo, initial= 0)
    E_dissipada_total = E_dissipada_integral[-1]
    Energia_total = E_mecânica + E_dissipada_integral

    # Erro entre os métodos de cálculo da energia dissipada

    Erro_E_dissipada = np.abs(
        Variacao_energia_mecanica - E_dissipada_integral
    )

    escala_energia = max(
        np.max(np.abs(E_cinética)),
        np.max(np.abs(E_potencial)),
        np.max(np.abs(E_mecânica)),
        np.finfo(float).eps
    )

    Erro_relativo_maximo = (
        np.max(Erro_E_dissipada) / escala_energia
    ) * 100

    # Detecção das interseções Ec = Ep

    diferenca = E_cinética - E_potencial

    t_intersecção = []
    E_intersecção = []

    for i in range(len(diferenca) - 1):

        if diferenca[i] == 0:

            t_intersecção.append(tempo[i])
            E_intersecção.append(E_cinética[i])

        elif diferenca[i] * diferenca[i + 1] < 0:

            alpha = (
                -diferenca[i] /
                (diferenca[i + 1] - diferenca[i])
            )

            t_cruzamento = tempo[i] + alpha * (
                tempo[i + 1] - tempo[i]
            )

            E_cruzamento = E_cinética[i] + alpha * (
                E_cinética[i + 1] - E_cinética[i]
            )

            t_intersecção.append(t_cruzamento)
            E_intersecção.append(E_cruzamento)

    # Verificação do último ponto

    if diferenca[-1] == 0:

        t_intersecção.append(tempo[-1])
        E_intersecção.append(E_cinética[-1])

    t_intersecção = np.array(t_intersecção)
    E_intersecção = np.array(E_intersecção)

    # Print dos dados obtidos na simulação

    print("Posição final - Método de Euler: ", S_x[-1], S_y[-1])
    print("Velocidade final (x) - Método de Euler: ", V_x[-1]) # pelo método de Euler
    print("Velocidade final (y) - Método de Euler: ", V_y[-1]) # pelo método de Euler
    print("Velocidade Terminal em X:", V_terminal_x)
    print("Velocidade Terminal em Y:", V_terminal_y)
    print("Módulo da Velocidade Terminal:", V_terminal)
    print("Energia cinética: ", E_cinética)
    print("Energia Potencial: ", E_potencial)
    print("Energia Mecânica: ", E_mecânica)
    print("Energia Dissipada por Variacao da Energia Mecanica(Euler): ", Variacao_energia_mecanica) 
    print("Energia Dissipada pela integral da potência: ", E_dissipada_integral)      
    print("Diferença entre métodos na E_dissipada: ", Erro_E_dissipada)
    print("Erro relativo máximo entre métodos na E_dissipada: ", Erro_relativo_maximo)
    print("Tempo de Impacto (s): ", t_impacto)
    print("Altura máxima (m): ", altura_maxima)
    print("Alcance (m): ", alcance)
    print("Velocidade Horizontal no Impacto (m/s): ", vx_impacto)
    print("Velocidade Vertical no Impacto (m/s): ", vy_impacto)
    print("Velocidade Resultante no  Impacto (m/s): ", V_impacto)
    print("Potência do arrasto mais próxima de zero:", np.max(P_arrasto))
    print("Potência do arrasto mais negativa:", np.min(P_arrasto))

    # Plotando os resultados(Posição, acumulo de erros entre os métodos, etc.)

    if mostrar_graficos:

        plt.figure(1)
        plt.xlabel("Posição Horizontal (m)")
        plt.ylabel("Posição Vertical (m)")
        plt.title("Trajetória do Projétil")
        plt.plot(S_x, S_y, label = "Trajetória")
        plt.legend()
        plt.show()

        plt.figure(2)
        plt.xlabel("Tempo (s)")
        plt.ylabel("Posição (m)")
        plt.title("Componentes da posição ao longo do tempo")
        plt.plot(tempo, S_x, label = "Posição Horizontal (m)")
        plt.plot(tempo, S_y, label = "Posição Vertical (m)")
        plt.legend()
        plt.show()

        plt.figure(3)
        plt.xlabel("Tempo (s)")
        plt.ylabel("Velocidade (m/s)")
        plt.title("Componentes da velocidade ao longo do tempo")
        plt.plot(tempo, V_x, label = "Velocidade Horizontal (m/s)")
        plt.plot(tempo, V_y, label = "Velocidade Vertical (m/s)")
        plt.legend()
        plt.show()

        plt.figure(4)
        plt.xlabel("Tempo (s)")
        plt.ylabel("Energia (J)")
        plt.title("Energia do projétil ao longo do tempo")
        plt.plot(tempo, E_cinética, label = "Energia Cinética")
        plt.plot(tempo, E_potencial, label = "Energia Potencial")
        plt.scatter(t_intersecção,E_intersecção, color="black", zorder=5, label="Interseção Ec = Ep")
        plt.plot(tempo, E_mecânica, label = "Energia Mecânica")
        plt.plot(tempo, Variacao_energia_mecanica, label = "Energia dissipada")
        plt.plot(tempo, E_dissipada_integral, label="Energia dissipada pela integral")
        plt.plot(tempo, Energia_total, label = "Energia Mecânica + Energia Dissipada")
        plt.legend()
        plt.show()

    resultados = {
        "tempo": tempo,
        "posicao_x": S_x,
        "posicao_y": S_y,
        "velocidade_x": V_x,
        "velocidade_y": V_y,
        "velocidade_x_impacto": vx_impacto,
        "velocidade_y_impacto": vy_impacto,
        "energia_cinetica": E_cinética,
        "energia_potencial": E_potencial,
        "energia_mecanica": E_mecânica,
        "variacao_energia_mecanica": Variacao_energia_mecanica,
        "energia_dissipada": E_dissipada_integral,
        "energia_dissipada_total": E_dissipada_total,
        "tempo_impacto": t_impacto,
        "alcance": alcance,
        "altura_maxima": altura_maxima,
        "velocidade_impacto": V_impacto}
    
    return resultados