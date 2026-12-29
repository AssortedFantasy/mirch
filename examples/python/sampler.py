"""Can a 1 V source charge the sample capacitor to 990 mV in 500 ns?"""

from mirch import Circuit


def sampler() -> Circuit:
    return (Circuit()
            .voltage("Vref", "ref", 0, 1)
            .resistor("Rdrive", "ref", "pad", 1000)
            .resistor("Rload", "pad", 0, "100k")
            .capacitor("Csample", "pad", 0, "100p", ic=0)
            .tran("500n", init="given", maxstep="2n", rtol=1e-6, atol=1e-9)
            .measure("sample", "v(pad) at=500n")
            .measure("charge", "i(Vref) integral"))


if __name__ == "__main__":
    with sampler().study() as design:
        for ohms in (1000, 680):
            trial = design.edit("Rdrive.r", ohms)
            result = trial.ask()
            voltage = result.value("sample", "V")
            charge = -result.value("charge", "C")
            slope = trial.sensitivity("Rdrive.r").ask().derivative("sample", "Rdrive.r", "V")
            verdict = "pass" if voltage >= .99 else "miss"
            print(f"{ohms:4} Ω   {voltage*1e3:.3f} mV   {charge*1e12:.3f} pC   "
                  f"{slope*1e6:.3f} µV/Ω   {verdict}")
