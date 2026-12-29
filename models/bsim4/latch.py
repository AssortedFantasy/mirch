"""Symmetric 6T hold and alternating column writes for the BSIM4 mode sweep."""


def _cell(suffix="", row="", col=""):
    q, qb = "q"+suffix, "qb"+suffix
    pullup = "pmos_vtg w=90n l=50n ad=1e-14 as=1e-14 pd=400n ps=400n"
    pulldown = "nmos_vtg w=180n l=50n ad=2e-14 as=2e-14 pd=600n ps=600n"
    access = "nmos_vtg w=120n l=50n ad=1.5e-14 as=1.5e-14 pd=500n ps=500n"
    return f"""Mpu1{suffix} {q} {qb} vdd vdd {pullup}
Mpd1{suffix} {q} {qb} 0 0 {pulldown}
Mpu2{suffix} {qb} {q} vdd vdd {pullup}
Mpd2{suffix} {qb} {q} 0 0 {pulldown}
Max1{suffix} bl{col} wl{row} {q} 0 {access}
Max2{suffix} blb{col} wl{row} {qb} 0 {access}
"""


def latch():
    return f"""* BSIM4 6T equilibrium, then write Q low
Vdd vdd 0 1
Vwl wl 0 pwl(0 0 200p 0 220p 1 400p 1)
Vbl_drv bl_drv 0 pwl(0 1 200p 1 220p 0 400p 0)
Rbl bl_drv bl 500
Vblb_drv blb_drv 0 1
Rblb blb_drv blb 500
Cbl bl 0 20f
Cblb blb 0 20f
{_cell()}.tran to=400p maxstep=2p
.measure initial v(q) at=0
.measure hold v(q) at=190p
.measure diff v(q,qb) at=200p
.measure edge v(q) fall=1 level=.2
.measure low v(q) at=400p
.measure high v(qb) at=400p
.end
"""


def array():
    # All sixteen cells start at the symmetric root. Only wordline
    # one rises. Leave the unselected cells unconstrained after t=50 ps.
    deck = """* BSIM4 4x4 SRAM, write 0101 to row one
Vdd vdd 0 1
Vwl0 wl0 0 0
Vwl1 wl1 0 pwl(0 0 50p 0 60p 1 250p 1 260p 0)
Vwl2 wl2 0 0
Vwl3 wl3 0 0
"""
    for col in range(4):
        for pin, value in (("bl", col%2), ("blb", 1-col%2)):
            name = f"{pin}{col}"
            deck += f"V{name}_s {name}_s 0 pwl(0 1 50p 1 60p {value})\nR{name} {name}_s {name} 200\n"
        deck += f"Cbl{col} bl{col} 0 15f\nCblb{col} blb{col} 0 15f\n"
    for row in range(4):
        for col in range(4):
            deck += _cell(f"_{row}_{col}", row, col)
    deck += ".tran to=400p maxstep=2p\n.measure diff v(q_1_0,qb_1_0) at=50p\n"
    for col in range(4):
        for pin in ("q", "qb"):
            deck += f".measure {pin}1{col} v({pin}_1_{col}) at=300p\n"
    return deck + ".end\n"


def validate(circuit, values):
    if not abs(values["diff"]) <= 1e-10:
        raise ValueError(f"{circuit} lost symmetry before wordline access, {values}")
    if circuit == "latch":
        if not (0 < values["initial"] < 1 and abs(values["hold"]-values["initial"]) <= 1e-10
                and 200e-12 < values["edge"] < 400e-12
                and abs(values["low"]) < .1 and abs(1-values["high"]) < .1):
            raise ValueError(f"6T hold or write failed, {values}")
    elif circuit == "array":
        for col in range(4):
            for pin, value in (("q", col%2), ("qb", 1-col%2)):
                if not abs(values[f"{pin}1{col}"]-value) < .1:
                    raise ValueError(f"4x4 write missed {pin}_1_{col}, {values}")
    else:
        raise ValueError(f"Unknown SRAM case {circuit}")
