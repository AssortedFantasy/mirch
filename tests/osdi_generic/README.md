# Descriptor-driven OSDI tests

Starting at `47fcc29`, the loader required one matching MOS descriptor.
Run this optional check from a combined build with a trusted OpenVAF
Reloaded v24.0.3mob compiler and the normal CMG 111 library installed.

```sh
python3 tests/osdi_generic/openvaf.py --openvaf /path/to/openvaf-r
```

The locally compiled [five-module fixture](cell.va) exercises the
descriptor stride, independent setup and sparse Jacobian writes. The
check includes a second library with an operating CMG 111 transistor,
records both hashes, and rejects duplicate names, wrong pin counts,
wrong parameter scope, integer truncation and bad bounds.

* Equal 1 kΩ branches give 0.5 V. A five-pin voltage driver multiplies
  it by three and adds 0.25 V, giving the observed 1.75 V and −1.75 mA
  into its output. A 0.5 V peak tone gave 0.75 V peak at the fundamental.
* Sixteen 1 kΩ sections at 1 V drew 62.5 µA. Shorting the first left
  fourteen private potentials and drew 66.6667 µA. The additional
  limiter fixture uses one state slot and drew 1 mA without limiting.
* The one-pin self-heated shunt measured 20.8333 mA at 2 V and a
  4.16667 K rise. Its 1 µJ/K heat capacity stored 4.16667 µJ.
  The rise solves T = 4(1 + T/100) with 100 K/W to ambient.
* At ω = 2 Mrad/s, the response is 1/(1 + area·(1+2j)). At unit area
  the measured phasor was 0.25−0.25j V and its derivative was
  −0.25+0.125j V per unit area. Both branches contributed about
  2.07201e−18 V²/Hz independently at 300.15 K.
* A 1 ns ramp into that same RC circuit gave 0.31606023 V at 500.5 ns.
  The accepted-grid derivative was −0.24999995 V per unit area. The
  test compares to the ramp average of an exponential and the limiting
  step derivative at one time constant.

These checks cover specific equations and OpenVAF ABI conventions.
They do not validate arbitrary Verilog-A features.

## The singular integrator counterexample

Try `out/mirch --osdi out/process/ihp/psp103_nqs.osdi tests/osdi_generic/nqs.cir`
with the trusted SG13G2 NQS library. The plain 49-node descriptor initially
failed the DC pivot at INT1. Requesting both Jacobians turned a Verilog-A
`idt` initial condition into a pure dynamic row, leaving the static system
singular. A separate DC evaluation requesting only the resistive rows
restored the initial condition. This card with W=1 µm, L=180 nm, drain
and gate at 1 V and source and body grounded returned −457.648124 µA into
the drain supply, matching ngspice 47. This checks a default-card DC
equation. AC and transient initialization for `idt` remain unverified,
as does any calibrated NQS workflow.
