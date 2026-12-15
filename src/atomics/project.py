import reactorModel as model

def main() -> None:
    fuelCompo = model.Fuel()
    FPCompo = model.FP()
    n_th0 = 0
    n_fast0 = 1e10 / model.V
    m_fuel = model.m_fuel

    model.print_data(fuelCompo)
    burnup = model.reactorModel(fuelCompo, FPCompo, 200, n_th0, n_fast0, m_fuel)

    print(f"burn-up: {burnup} MWj/kg")

if __name__ == "__main__":
    main()
