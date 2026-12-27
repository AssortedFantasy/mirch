# Third-party material in Mirch

Mirch's original code and examples use the [MIT license](LICENSE).
The SKY130 component below carries its own notice. A default build
needs no external simulator, process kit or compact model source.
Requests for SHA-256 hashes use the system's
[OpenSSL 3](https://openssl-library.org/source/license/) through
[libcrypto](src/version.cpp).

## What travels with the source

- The `Nand` component in [nand.mi](examples/mi/sky130/nand.mi) adapts
  [sky130_fd_sc_hd__nand2_1.spice](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd/blob/ac7fb61f06e6470b94e8afdf7c25268f62fbd7b1/cells/nand2/sky130_fd_sc_hd__nand2_1.spice).
  **Copyright 2020 The SkyWater PDK Authors.** The four devices retain
  their orientation and geometry. Mirch names the instances and internal
  node and expresses dimensions in SI units. Keep the notice and the
  [Apache License 2.0](LICENSES/Apache-2.0.txt) with the adaptation.
  The [experiment](examples/mi/sky130/README.md) obtains the process
  parameters separately.
- The [noise comparison](bench/noise/README.md) uses the resistor values
  and filter configurations of `examples/noise/resdiv.cir` from
  [ngspice](https://ngspice.sourceforge.io/devel.html). Mirch supplies
  its own decks, analysis requests and analytic checks.

## What a local model build adds

We acknowledge the University of California and the UC Berkeley BSIM
Research Group for developing [BSIM4](https://www.bsim.berkeley.edu/models/bsim4/)
and [BSIM-CMG](https://www.bsim.berkeley.edu/models/bsimcmg/).

The [model installer](tools/models.py) records input revisions and hashes.
Use the corresponding **full upstream release** to review terms. A cache
containing just the files needed for compilation can omit license files.

- [BSIM4](models/bsim4/README.md) links C objects built from
  [ngspice 47](https://ngspice.sourceforge.io/gitaccess.html). Review
  `COPYING`, each `B4TERMS_OF_USE` in `src/spicelib/devices/bsim4{,v5,v6,v7}`
  and the individual headers. For example, 4.8.3's `bsim4/b4ld.c` names
  the [Educational Community License 2.0](https://opensource.org/license/ECL-2.0).
- [OSDI](models/osdi/README.md) builds use ngspice's `src/osdi/osdi.h`
  (Copyright 2022 SemiMod GmbH, [MPL 2.0](https://www.mozilla.org/en-US/MPL/2.0/)).
  [OpenVAF Reloaded](https://github.com/OpenVAF/OpenVAF-Reloaded) compiles
  external Verilog-A into native modules. Check both the input model
  notices and any code included in the compiled module.
- [Xyce 7.10](https://github.com/Xyce/Xyce/releases/tag/Release-7.10.0)
  supplies two different model versions. For [BSIM-CMG 111.2.1](models/osdi/build.py)
  see `utils/ADMS/examples/BSIM-CMG_111.2.1_06062022/LICENSE.txt`
  ([ECL 2.0](https://opensource.org/license/ECL-2.0)).
  For [107.0.0](models/osdi/build107.py) see the source headers and
  `doc/Common_Guide_Files/licenses/BSIM-CMG_COPYRIGHT.txt`. The UC terms
  there address charges for UC code, acknowledgment, export and retaining
  copyright notices.

## Process kits and experiments

The [PDK guide](docs/pdk.md) describes local installation. Model cards,
device equations and cell libraries can come from different authors.
Check each input, including when exporting a converted deck.

| Recipe | Sources to check |
| --- | --- |
| [SKY130](bench/pdk/README.md) | [Primitives](https://github.com/google/skywater-pdk-libs-sky130_fd_pr) and [HD cells](https://github.com/google/skywater-pdk-libs-sky130_fd_sc_hd) |
| [GF180MCU](bench/gf180/README.md) | [GlobalFoundries primitives](https://github.com/google/globalfoundries-pdk-libs-gf180mcu_fd_pr) and the downloaded model headers |
| [ASAP7](bench/asap7/README.md) | [r1p7 kit](https://github.com/The-OpenROAD-Project/asap7_pdk_r1p7) and [7.5-track cells](https://github.com/The-OpenROAD-Project/asap7sc7p5t_28) have separate BSD 3-Clause notices. The [cell exporter](examples/asap7/cells.py) preserves the cell license. |
| [SG13G2](bench/ihp/README.md) | [IHP Open PDK](https://github.com/IHP-GmbH/IHP-Open-PDK) and the PSP device headers under `ihp-sg13g2/libs.tech/verilog-a/psp103/` |
| [Academic cards](bench/academic/README.md) | [NC State FreePDK45](https://eda.ncsu.edu/freepdk/freepdk45/) kit README and [Predictive Technology Model](https://mec.umn.edu/ptm/) inputs |
| [FPGA switch](examples/coffe/README.md) | External [COFFE](https://github.com/vaughnbetz/COFFE) checkout, generated circuits and their model inputs |

## Sharing a reproducer

Prefer an original small circuit or a script with public acquisition steps,
versions, hashes and a replay command. Keep private decks and process data
out of contributions, including logs and screenshots. Check that you can
share any measured data. Review the applicable terms before distributing
external sources, linked executables, compiled modules or converted cards.
A checksum identifies the input. It grants no redistribution rights.
