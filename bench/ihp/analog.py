"""Deterministic SG13G2 analog components in SI, using the pinned ngspice cards."""
from pathlib import Path
import re

from . import build

FILES = {
    "cornerDIO.lib": "28e747e8f7437a3f539c5cc36f50c9d17c57c03ed463a4c9ee8f0a93a823fe0b",
    "diodes.lib": "e6211bd0318122fbeb707498ede893223c332098cbb21c441b28b9d8c365e83d",
    "sg13g2_dschottky_nbl1_mod.lib": "c3552c165acd21524043ff9a9b3938c71565722466e9568cf6b109408d5ff6da",
    "cornerCAP.lib": "4fc4a0f17ca2aef66ca38c2d2e7cead3307b69508d304ed073129565ec1c3e56",
    "capacitors_mod.lib": "ff9eb4cc9fdccc0645d9db0bd37e25e9fee2a633765910a7f55ac2084c49695f",
    "cornerHBT.lib": "b907e1b9681d4ca389e511525dda0babe4193e9893d1ba07fad5751e6a08eddd",
    "sg13g2_hbt_mod.lib": "370f15b1a125a58cc44964cc7291f7d018e7b74c6731bd332a00fab53f94503d",
}
# One independent family change per section. Multiple components imports
# can select different sections of one process.lib in a single design.
NORMALIZATION = ("SG13G2 Schottky substrate uses 1 fA avalanche current at BV in addition "
                 "to thermal leakage. Use below breakdown.")
CORNERS = ("tt", "dio_ss", "dio_ff", "cap_bcs", "cap_wcs", "hbt_bcs", "hbt_wcs")


def sources(root, fetch, resistor=False):
    pins = {str(build.MODELS/name): digest for name,digest in FILES.items()}
    if resistor:
        from . import r3
        pins.update(r3.pins())
    build.ensure_files(root,pins,fetch)
    # The HBT source contains Latin-1 µ and ° in its comments. Verify
    # raw git bytes first, including when GitHub renders the file as UTF-8.
    text = {Path(name).name: build.checked(root/name,digest).decode("latin-1")
            for name,digest in pins.items() if name.endswith(".lib")}
    return text,pins


def section(source, name, dependency):
    hit = re.search(rf"^\.LIB\s+{name}\s*$([\s\S]+?)^\.ENDL\s+{name}\s*$",source,re.M)
    if not hit or dependency not in hit[1]:
        raise ValueError(f"missing {name} dependency {dependency}")
    return dict(re.findall(r"\.param\s+(\w+)\s*=\s*([^\s]+)",hit[1]))


def substitute(body, values):
    return re.sub(r"\b\w+\b", lambda m: values.get(m[0],m[0]), body)


def devices(body):
    return "\n".join(line.rstrip() for line in body.splitlines()
                     if line.strip() and not line.lstrip().startswith("*"))


def diodes(text, corner):
    # The antenna diodes use separate area, perimeter and corner cells.
    # Their relative areas are already computed in square microns, microns
    # and unit corners. Retain these local conversions exactly once.
    body = devices(text["diodes.lib"].split(".ends dpantenna")[0]+".ends dpantenna")
    body = body.replace(" 1 2 ", " p n ")
    if body.count(".MODEL ") != 6 or body.count(".subckt ") != 2:
        raise ValueError("unexpected antenna diode topology")
    schottky = "sg13g2_dschottky_nbl1_mod.lib"
    params = section(text["cornerDIO.lib"],corner,schottky)
    models = ".model mod1_pnp pnp"+text[schottky].split(".model mod1_pnp pnp")[1]
    models = re.sub(r"\s*=\s*","=",substitute(models,params))
    active,sub = devices(models).split(".model dsub_mod d (")
    # At 27 C the substrate IS * area is already 0.998375 fA.
    # Above that, a specified *net* IBV of 1 fA can be below leakage.
    # Use the parallel level-3 avalanche law, normalizing IBV to one
    # instance (not one square micron). Leave IS, RS and CJ untouched.
    if "+ ibv=1E-15" not in sub:
        raise ValueError("unexpected Schottky breakdown normalization")
    sub = sub.replace("+ ibv=1E-15","+ ibv={1e-15/(ls*ws)}")
    return f"""{body}
{active.strip()}
.subckt schottky_nbl1 a c s l=1u w=300n nx=1 ny=1
.param ls={{nx*(l+2u)/1u+.5}} ws={{ny*(w+1.7u)/1u+.5}} size={{nx*ny*l*w/1p}}
* Parallel substrate avalanche, 1 fA total at BV in addition to thermal leakage.
.model dsub_mod d (level=3
{sub}
Dmain 1 c dmain_mod area={{size}}
Drev c 1 drev_mod area={{size}}
Dsub s c dsub_mod area={{ls*ws}}
Q1 a c s mod1_pnp area={{size}}
Rsmain a 1 {{1360/(nx*ny)}} tc1=2.975e-3 tc2=4.630e-6
Cstray a c {{2.185e-14/25*nx*ny}}
Cin a s {{5e-16/5*nx}}
Cdsub c 2 {{1.7e-14/168*ls*ws}}
Csub 2 s 6e-16
Rsub 2 s 1e4
.ends schottky_nbl1"""


def bipolar(text, corner):
    source = "sg13g2_hbt_mod.lib"
    params = section(text["cornerHBT.lib"],corner,source)
    # The other transistors in this file are VBIC devices. Select just
    # the Gummel-Poon subcircuit and its preceding nominal coefficients.
    defaults,part = text[source].split(".subckt pnpMPA c b e")
    constants = ".param ccb0"+defaults.split(".param ccb0")[1].splitlines()[0]
    card = ".model pnpMPA_mod pnp"+part.split(".model pnpMPA_mod pnp")[1]
    return f""".subckt pnpMPA c b e a=2p p=6u ac=13.33p pc=14.64u
{constants}
.param dev_a={{a*1e12}} sub_a={{ac*1e12}}
QpnpMPA c b e pnpMPA_mod area={{dev_a}}
{devices(substitute(card,params))}"""


def capacitors(text, corner):
    params = section(text["cornerCAP.lib"],corner,"capacitors_mod.lib")
    density = 1e12
    for factor in params["cap_carea"].split("*"):
        density *= float(factor)
    # Keep the original geometry expressions for the RF ladder. The
    # SI core card takes metres rather than micron counts.
    rf = text["capacitors_mod.lib"].split(".param lplate_val")[1].split(".if")[0]
    return f""".model cmim_core c tc1=3.6e-6 tc2=2e-9 tnom=27 cj={density} cjsw=40p
.subckt cap_cmim plus minus l=7u w=7u
R1 plus 1 55m
C1 1 minus cmim_core l={{l}} w={{w}}
.ends cap_cmim
.subckt cap_rfcmim plus minus bn l=7u w=7u wfeed=2u
.param sf=1u
.param lplate_val{rf.rstrip()}
Cic1 plus bn 1e-18
Cic2 minus bn 1e-18
Lskin plus 2 {{lskin_val}}
Rskin plus 2 {{rskin_val}}
Lmim 2 3 {{max(lplate_val+lfeed_val-lskin_val,1e-18)}}
Rmim 3 4 {{rmim_val}}
Cmim 4 5 cmim_core l={{l}} w={{w}}
Cox 5 51 {{cox_val}}
Csub 51 bn {{csub_val}}
Rsub 51 bn {{max(rsub_val,10m)}}
Lfeed 5 minus {{max(lfeed_val,1e-18)}}
Rdummy 5 bn 1G
.ends cap_rfcmim"""


def library(text, selection, resistor=False):
    def choose(family, nominal="typ"):
        return selection if selection.startswith(family+"_") else family+"_"+nominal

    lines = [f"* SG13G2 {build.REVISION} deterministic analog devices, SI",
             "* Derived from IHP PDK Authors (2023), Apache-2.0",
             "* https://www.apache.org/licenses/LICENSE-2.0",
             diodes(text,choose("dio","tt")), capacitors(text,choose("cap")),
             bipolar(text,choose("hbt"))]
    if resistor:
        from . import r3
        lines.append(r3.library(text,choose("res")))
    return "\n".join(lines)+"\n"


def starter(corner, resistor):
    name = "divider.mi" if resistor else "detector.mi"
    design = Path(__file__).with_name(name).read_text()
    selection = f'"process.lib" section {corner}' if corner else '"process.inc" spice'
    return design.replace('"process.lib" section tt',selection)
