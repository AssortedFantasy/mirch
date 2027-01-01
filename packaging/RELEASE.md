A 240 µm metal wire has 500 ps to charge a MIM capacitor to 1.71 V. At the high-resistance, high-capacitance corner, **284 nm misses by 270 µV. 285 nm clears by 601 µV.** Mirch 0.4.0 includes the [SKY130 example](https://github.com/AssortedFantasy/mirch/blob/v0.4.0/bench/pdk/SKYFAMILY.md#wire-settling) and a native Windows x64 build.

```sh
python -m pip install mirch==0.4.0
mirch pdk init sky130 wire --analog-only --all-corners --fetch
mirch run wire/settle.mi fab.section=hh width=284nm
mirch run wire/settle.mi fab.section=hh width=285nm
mirch sensitivity wire/settle.mi fab.section=hh --wrt width --json
```

Use `uvx mirch@0.4.0` in place of `mirch` for a one-off command. The first PDK command fetches verified public inputs. The generated design runs offline.

## Device models and process corners

- [SKY130](https://github.com/AssortedFantasy/mirch/blob/v0.4.0/docs/pdk.md#check-a-sky130-wire-and-mim-load) adds resistors, contact and interconnect models, MIM, PNP and junction devices. Select RC and transistor corners independently.
- [GF180MCU](https://github.com/AssortedFantasy/mirch/blob/v0.4.0/docs/pdk.md#bind-gf180-resistors-capacitors-and-transistors) adds poly, metal, diffusion and well resistors, MIM, charge-based MOS capacitors, eight junction devices and ten bipolar layouts.
- [IHP SG13G2](https://github.com/AssortedFantasy/mirch/blob/v0.4.0/bench/ihp/analog.md) adds a Schottky detector, MIM and RF MIM, antenna diodes, PNP and an optional R3_CMC electrothermal divider. Use the Schottky below substrate breakdown. Its export treats the 1 fA avalanche target as additive to leakage.
- Level 3 junctions include area and sidewall currents, stored charge and temperature scaling. Bipolar devices support temperature-dependent contacts and bias-dependent base spreading resistance. Checked wrapper sensitivities follow active min, max and log expressions.

## Install

Wheels and standalone archives cover Linux x86-64 and ARM64 (glibc 2.28+, OpenSSL 3), Apple Silicon (macOS 15+) and [Windows x64](https://github.com/AssortedFantasy/mirch/blob/v0.4.0/docs/platforms.md#windows-x64). Extract the whole archive and run `bin/mirch run examples/mirror.cir` or `.\bin\mirch.exe run examples\mirror.cir` in PowerShell. Windows binaries are unsigned.

BSIM4 is built in. Python 3.10+ runs the API and helper commands. Process libraries and native OSDI modules are separate. Load only trusted modules for the target platform.

Mirch remains experimental. These comparisons cover selected electrical models and design examples. Use the [PDK guide](https://github.com/AssortedFantasy/mirch/blob/v0.4.0/docs/pdk.md) for supported families, parameter mappings and limits.
