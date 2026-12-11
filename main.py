from Models.ideal import simular_lancamento_ideal
from Models.linear_drag import simular_lancamento_arrasto_linear

# Parâmetros do Lançamento Oblíquo

dt = 0.00005 # Passo temporal em segundos

print("\n=== SIMULADOR DE LANÇAMENTO DE PROJÉTEIS ===")

print("\nEscolha o modelo físico:")
print("1 - Lançamento ideal(sem resistência do ar)")
print("2 - Arrasto linear")
print("3 - Arrasto quadrático(em desenvolvimento)")

modelo = input("\nDigite o número do modelo desejado: ")

print("\n--- Condições iniciais ---")

print(
    "\nVelocidade inicial (m/s): "
    "módulo da velocidade com que o projétil "
    "começa seu movimento."
)
V0 = float(input("Velocidade inicial: "))

print(
    "\nÂngulo do Lançamento(Em graus): "
    "Ângulo com que o projétil será lançado"
)

ângulo = float(input("Digite o ângulo de lançamento: "))


print(
    "\nAceleração gravitacional (m/s²): "
"Módulo da aceleração gravitacional local. "
"Considere um valor positivo."
)
g = float(input("Gravidade: "))

print(
    "\nPosição Horizontal: "
    "Posição Horizontal em que o projétil "
    "começa seu movimento."
)

Sx_0 = float(input("Posição Horizontal: "))

print(
    "\nAltura inicial: "
    "Altura em que o projétil começa seu "
    "movimento."
)

Sy_0 = float(input("Altura inicial: "))

print(
    "\nMassa do projétil: "
    "Massa do projétil a ser lançado"
)

m = float(input("Massa do projétil: "))

if modelo == "1":
    simular_lancamento_ideal(V0, ângulo, g, Sx_0, Sy_0, m)

elif modelo == "2":

    print(
        "\nCoeficiente de Arrasto Linear: "
        "constante de proporcionalidade entre a força de "
        "resistência do fluido e a velocidade do objeto.\n"
        "Seu valor depende do fluido, da geometria e das "
        "dimensões do projétil.\n"
        "Neste modelo, considere um valor positivo."
    )

    b = float(input("Coeficiente de Arrasto Linear: "))

    simular_lancamento_arrasto_linear(V0, ângulo, g, Sx_0, Sy_0, b, m, dt)

else:
    print("Opção inválida.")