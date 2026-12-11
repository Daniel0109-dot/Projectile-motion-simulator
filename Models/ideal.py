import numpy as np
import matplotlib.pyplot as plt

def simular_lancamento_ideal(V0, ângulo, g, Sx_0, Sy_0, m):

    # Calcular os componentes da velociade inicial

    Vx = V0 * np.cos(np.radians(ângulo))
    Vy = V0 * np.sin(np.radians(ângulo))
    V_resultante_inicial = np.sqrt(Vx**2 + Vy**2) 

    # Calcular o tempo de voo

    t_impacto = (Vy + np.sqrt(Vy**2 + 2 * g * Sy_0)) / g

    tempo = np.linspace(0, t_impacto, 10001)

    # Calcular a posição horizontal e vertical do projétil ao longo do tempo

    S_x = Sx_0 + Vx*tempo 
    S_y = Sy_0 + Vy*tempo - (g*tempo**2)/2
    V_x = np.full_like(tempo, Vx)
    V_y= Vy - g*tempo
    V_resultante = np.sqrt(Vx**2 + V_y**2)
    alcance_analítico = (Vx * t_impacto)
    alcance = S_x[-1] - Sx_0
    E_cinética = m*(V_resultante**2)/2
    Ep_gravitacional = m*g*S_y
    E_mecânica = E_cinética + Ep_gravitacional
    diferenca = E_cinética - Ep_gravitacional
    Intersecção = np.argmin(np.abs(diferenca))
    t_intersecção = tempo[Intersecção]
    E_intersecção = E_cinética[Intersecção]
    
    # Extrair algumas informações da simulação

    indice_V_min = np.argmin(V_resultante)
    V_min = V_resultante[indice_V_min]
    indice_altura_maxima = np.argmax(S_y)
    t_max = tempo[indice_altura_maxima]
    S_x_altura_maxima = S_x[indice_altura_maxima]
    S_y_altura_maxima = S_y[indice_altura_maxima]
    t_altura_maxima = tempo[indice_altura_maxima]
    V_impacto = V_resultante[-1]
    altura_maxima = Sy_0 + Vy*t_max - (g*t_max**2)/2
    
    # Mostrar matriz de informações

    print("Velocidade horizontal inicial(m/s): ", Vx)
    print("Velocidade vertical inicial(m/s): ", Vy)
    print("Velocidade resultante inicial (m/s): ", V_resultante_inicial)
    print("Velocidade resultante mínima (m/s): ", V_min)
    print("Tempo de voo(s): ", t_impacto)
    print("Tempo até a altura máxima(s): ", t_altura_maxima)
    print("Altura máxima:", S_y_altura_maxima)
    print("Altura máxima analítica: ", altura_maxima)
    print("Erro da altura máxima:", np.abs(altura_maxima - np.max(S_y)))
    print("Alcance horizontal: ", alcance)
    print("Alcance horizontal analítico: ", alcance_analítico)
    print("Erro do alcance:", np.abs(alcance_analítico - alcance))
    print("Posição da altura máxima(x, y): ", S_x_altura_maxima, S_y_altura_maxima)
    print("Tempo na altura máxima(s): ", t_altura_maxima)
    print("Velocidade de impacto (m/s): ", V_impacto)
    print("Energia cinética: ", E_cinética)
    print("Energia Potencial Gravitacional: ", Ep_gravitacional)
    print("Energia Mecânica: ", E_mecânica)

    # Mostar gráfico da trajetória do projétil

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
    plt.plot(tempo, Ep_gravitacional, label = "Energia Potencial Gravitacional")
    plt.plot(tempo, E_mecânica, label = "Energia Mecânica")
    plt.scatter(t_intersecção,E_intersecção, color="black", zorder=5, label="Interseção Ec = Ep")
    plt.legend()
    plt.grid()
    plt.show()