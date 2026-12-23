import numpy as np
import matplotlib.pyplot as plt

def simular_lancamento_ideal(Vx, Vy, ax, ay, Sx_0, Sy_0, m, mostrar_graficos):

    from Models.validation import (validar_parametros_finitos, validar_parametros_positivos)
    
    validar_parametros_finitos(
    Vx=Vx,
    Vy=Vy,
    ax=ax,
    ay=ay,
    Sx_0=Sx_0,
    Sy_0=Sy_0,
    m=m
)

    validar_parametros_positivos(m=m)

    if Sy_0 < 0:
        raise ValueError(
        "A altura inicial não pode ser negativa."
    )
    
    # Calcular a velocidade resultante inicial

    V_resultante_inicial = np.sqrt(Vx**2 + Vy**2) 

   # Calcular o tempo de impacto

    if Sy_0 == 0:

        if Vy < 0 or (Vy == 0 and ay <= 0):
            t_impacto = 0

        elif Vy > 0 and ay < 0:
            t_impacto = -2 * Vy / ay

        else:
            raise ValueError(
                "O projétil não retornará ao solo para essas condições."
            )

    elif ay == 0:

        if Vy < 0:
            t_impacto = -Sy_0 / Vy

        else:
            raise ValueError(
                "O projétil não atingirá o solo para essas condições."
            )

    else:

        discriminante = Vy**2 - 2*ay*Sy_0

        if discriminante < 0:
            raise ValueError(
                "Não existe impacto com o solo para essas condições."
            )

        t1 = (-Vy - np.sqrt(discriminante)) / ay
        t2 = (-Vy + np.sqrt(discriminante)) / ay

        tempos_validos = [t for t in (t1, t2) if t > 0]

        if tempos_validos:
            t_impacto = min(tempos_validos)

        else:
            raise ValueError(
                "Não existe impacto futuro para essas condições."
            )
        
    if t_impacto == 0:
        tempo = np.array([0.0])
    else:
        tempo = np.linspace(0, t_impacto, 10001)

    # Calcular a posição horizontal e vertical do projétil ao longo do tempo

    S_x = Sx_0 + Vx*tempo + (ax*tempo**2)/2
    S_y = Sy_0 + Vy*tempo + (ay*tempo**2)/2
    V_x = Vx + ax*tempo
    V_y= Vy + ay*tempo
    V_resultante = np.sqrt(V_x**2 + V_y**2)
    alcance_analítico = Vx*t_impacto + (ax*t_impacto**2)/2
    alcance = S_x[-1] - Sx_0
    E_cinética = m*(V_resultante**2)/2
    E_potencial = -m*(ax*S_x + ay*S_y)
    E_mecânica = E_cinética + E_potencial
    
    # Calcular interseções Ec=Ep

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

    E_dissipada_total = 0
    
    # Extrair algumas informações da simulação

    aceleracao_quadrada = ax**2 + ay**2

    if aceleracao_quadrada > 0:
        t_min = -(Vx*ax + Vy*ay) / aceleracao_quadrada
        t_min = np.clip(t_min, 0, t_impacto)
    else:
        t_min = 0

    V_min = np.sqrt(
        (Vx + ax*t_min)**2 +
        (Vy + ay*t_min)**2
    )

    indice_altura_maxima = np.argmax(S_y)
    t_altura_maxima = tempo[indice_altura_maxima]
    S_x_altura_maxima = S_x[indice_altura_maxima]
    altura_maxima = S_y[indice_altura_maxima]

    # Velocidade no Impacto

    V_impacto = V_resultante[-1]
    V_x_impacto = V_x[-1]
    V_y_impacto = V_y[-1]

    if ay < 0 and Vy > 0:
        t_altura_maxima_analitica = -Vy / ay

        if t_altura_maxima_analitica <= t_impacto:
            altura_maxima_analitica = Sy_0 - (Vy**2)/(2*ay)
        else:
            t_altura_maxima_analitica = t_impacto
            altura_maxima_analitica = 0

    else:
        t_altura_maxima_analitica = 0
        altura_maxima_analitica = Sy_0

    S_x_altura_maxima_analítica = Vx*t_altura_maxima_analitica + (ax*t_altura_maxima_analitica**2)/2 + Sx_0
        
    # Mostrar matriz de informações

    print("Velocidade horizontal inicial(m/s): ", Vx)
    print("Velocidade vertical inicial(m/s): ", Vy)
    print("Velocidade resultante inicial (m/s): ", V_resultante_inicial)
    print("Velocidade resultante mínima (m/s): ", V_min)
    print("Tempo de voo(s): ", t_impacto)
    print("Tempo até a altura máxima(s): ", t_altura_maxima)
    print("Altura máxima numérica: ", altura_maxima)
    print("Altura máxima analítica: ", altura_maxima_analitica)
    print("Erro da altura máxima:", np.abs(altura_maxima_analitica - altura_maxima))
    print("Alcance horizontal: ", alcance)
    print("Alcance horizontal analítico: ", alcance_analítico)
    print("Erro do alcance:", np.abs(alcance_analítico - alcance))
    print("Posição da altura máxima(x, y): ", S_x_altura_maxima, altura_maxima)
    print("Posição da altura máxima analítica(x, y): ", S_x_altura_maxima_analítica, altura_maxima_analitica)
    print("Tempo na altura máxima(s): ", t_altura_maxima)
    print("Tempo na altura máxima analítica(s): ", t_altura_maxima_analitica)
    print("Velocidade de impacto (m/s): ", V_impacto)
    print("Variação máxima da energia mecânica:",np.max(np.abs(E_mecânica - E_mecânica[0])),"J")
    # Mostrar gráficos da simulação

    if mostrar_graficos:
        plt.figure(1, figsize=(10, 6))
        plt.xlabel("Posição Horizontal (m)")
        plt.ylabel("Posição Vertical (m)")
        plt.title("Trajetória do projétil")
        plt.plot(S_x, S_y)
        plt.grid()
        plt.show()    

        plt.figure(2, figsize=(10, 6))
        plt.xlabel("Tempo (s)")
        plt.ylabel("Posição(m)")
        plt.title("Componentes da posição ao longo do tempo")
        plt.plot(tempo, S_x, label="Posição Horizontal (m)")
        plt.plot(tempo, S_y, label="Posição Vertical (m)")
        plt.legend()
        plt.grid()
        plt.show()

        plt.figure(3, figsize=(10, 6))
        plt.xlabel("Tempo (s)")
        plt.ylabel("Velocidade (m/s)")
        plt.title("Componentes da velocidade ao longo do tempo")
        plt.plot(tempo, V_x, label="Velocidade horizontal")
        plt.plot(tempo, V_y, label="Velocidade vertical")
        plt.legend()
        plt.grid()
        plt.show()

        plt.figure(4, figsize=(10, 6))
        plt.xlabel("Tempo (s)")
        plt.ylabel("Energia (J)")
        plt.title("Energia do projétil ao longo do tempo")
        plt.plot(tempo, E_cinética, label = "Energia Cinética")
        plt.plot(tempo, E_potencial, label = "Energia Potencial")
        plt.plot(tempo, E_mecânica, label = "Energia Mecânica")
        plt.scatter(t_intersecção,E_intersecção, color="black", zorder=5, label="Interseção Ec = Ep")
        plt.legend()
        plt.grid()
        plt.show()


    resultados = {
    "tempo": tempo,
    "posicao_x": S_x,
    "posicao_y": S_y,
    "velocidade_x": V_x,
    "velocidade_y": V_y,
    "energia_cinetica": E_cinética,
    "energia_potencial": E_potencial,
    "energia_mecanica": E_mecânica,
    "energia_dissipada_total": E_dissipada_total,
    "tempo_impacto": t_impacto,
    "velocidade_x_impacto": V_x_impacto,
    "velocidade_y_impacto": V_y_impacto,
    "alcance": alcance,
    "altura_maxima": altura_maxima,
    "velocidade_impacto": V_impacto
}
    
    return resultados