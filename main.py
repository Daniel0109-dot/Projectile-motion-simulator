import numpy as np
import matplotlib.pyplot as plt

# Parâmetros do Lançamento Oblíquo

V0 = 100 # Em m/s
ângulo = 45 # Em graus
g = 9.81 # Em m/s^2
Sx_0 = 20 # Em metros
Sy_0 = 10 # Em metros

# Calcular os componentes da velociade inicial

Vx = V0 * np.cos(np.radians(ângulo))
Vy = V0 * np.sin(np.radians(ângulo))

# Inserir resistência do ar depois

# Calcular o tempo de voo

t_impacto = (Vy + np.sqrt(Vy**2 + 2 * g * Sy_0)) / g

tempo = np.linspace(0, t_impacto, 1001)

# Calcular a posição horizontal e vertical do projétil ao longo do tempo

S_x = Sx_0 + Vx*tempo
S_y = Sy_0 + Vy*tempo - (g*tempo**2)/2
V_y= Vy - g*tempo
alcance = S_x[-1] - Sx_0

# Mostar matriz de informações

print("Velocidade horizontal(m/s): ", Vx)
print("Velocidade vertical inicial(m/s): ", Vy)
print("Altura máxima: ", np.max(S_y))
print("Alcance horizontal: ", alcance)

# Mostar gráfico da trajetória do projétil
fig, ax = plt.subplots(3, 1,figsize=(14, 8))

ax[0].plot(S_x, S_y)
ax[0].set_title("Trajetória do projétil")
ax[0].set_xlabel("Posição horizontal (m)")
ax[0].set_ylabel("Posição vertical (m)")

ax[1].plot(tempo, V_y)
ax[1].set_title("Velocidade vertical do projétil ao longo do tempo")
ax[1].set_xlabel("Tempo (s)")
ax[1].set_ylabel("Velocidade vertical (m/s)")

ax[2].plot(tempo, S_x)
ax[2].set_title("Posição horizontal do projétil ao longo do tempo")
ax[2].set_xlabel("Tempo (s)")
ax[2].set_ylabel("Posição horizontal (m)")

ax[0].grid()
ax[1].grid()
ax[2].grid()

plt.tight_layout()
plt.show()