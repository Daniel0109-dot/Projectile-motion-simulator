
from Models.ideal import simular_lancamento_ideal
from Models.linear_drag import simular_lancamento_arrasto_linear
from Models.quadratic_drag import simular_lancamento_quadratico


def main():

    # Parâmetros gerais

    dt = 0.00001  # Passo temporal (s)

    print("\n" + "=" * 50)
    print("SIMULADOR DE LANÇAMENTO DE PROJÉTEIS".center(50))
    print("=" * 50)

    # Escolha do modelo físico

    print("\nEscolha o modelo físico:")
    print("1 - Lançamento ideal (sem resistência do ar)")
    print("2 - Arrasto linear")
    print("3 - Arrasto quadrático")

    modelo = input("\nDigite o número do modelo desejado: ").strip()

    if modelo not in ("1", "2", "3"):
        print("\nOpção inválida. Encerrando o programa.")
        return

    # Condições iniciais

    print("\n--- CONDIÇÕES INICIAIS ---")

    print(
        "\nVelocidade horizontal inicial (m/s): "
        "componente horizontal da velocidade inicial."
    )
    Vx = float(input("Velocidade horizontal inicial: "))

    print(
        "\nVelocidade vertical inicial (m/s): "
        "componente vertical da velocidade inicial."
    )
    Vy = float(input("Velocidade vertical inicial: "))

    print(
        "\nAceleração horizontal externa (m/s²): "
        "aceleração externa aplicada ao projétil."
    )
    ax = float(input("Aceleração horizontal externa: "))

    print(
        "\nAceleração vertical externa (m/s²): "
        "aceleração externa aplicada ao projétil.\n"
        "Considere o sentido positivo como para cima."
    )
    ay = float(input("Aceleração vertical externa: "))

    print(
        "\nPosição horizontal inicial (m): "
        "coordenada horizontal de partida."
    )
    Sx_0 = float(input("Posição horizontal inicial: "))

    print(
        "\nAltura inicial (m): "
        "coordenada vertical de partida."
    )
    Sy_0 = float(input("Altura inicial: "))

    print(
        "\nMassa do projétil (kg): "
        "massa do objeto lançado."
    )
    m = float(input("Massa do projétil: "))

    # Execução do modelo escolhido

    if modelo == "1":

        simular_lancamento_ideal(
            Vx, Vy, ax, ay, Sx_0, Sy_0, m,
            mostrar_graficos=True
        )

    elif modelo == "2":

        print(
            "\n--- PARÂMETROS DO ARRASTO LINEAR ---\n"
            "\nCoeficiente de arrasto linear (kg/s): "
            "constante de proporcionalidade entre a força "
            "de resistência do fluido e a velocidade.\n"
            "Seu valor depende do fluido e das características "
            "geométricas do projétil.\n"
        )

        b = float(input("Coeficiente de arrasto linear: "))

        simular_lancamento_arrasto_linear(
            Vx, Vy, ax, ay, Sx_0, Sy_0, b, m, dt,
            mostrar_graficos=True
        )

    elif modelo == "3":

        print("\n--- PARÂMETROS DO ARRASTO QUADRÁTICO ---")

        C_d = float(
            input("\nCoeficiente de arrasto (adimensional): ")
        )

        A_f = float(
            input("Área frontal do projétil (m²): ")
        )

        p = float(
            input("Densidade do fluido (kg/m³): ")
        )

        simular_lancamento_quadratico(
            Vx, Vy, ax, ay, Sx_0, Sy_0,
            C_d, m, A_f, p, dt,
            mostrar_graficos=True
        )


if __name__ == "__main__":
    
    try:
        main()

    except (ValueError, TypeError, RuntimeError) as erro:
        print(f"\nNão foi possível executar a simulação: {erro}")