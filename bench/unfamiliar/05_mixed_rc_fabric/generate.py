"""Deterministic generator for the 256-transistor mixed BSIM4 + BSIM-CMG switching fabric."""
from pathlib import Path

HERE = Path(__file__).resolve().parent


def build_fabric(cc_f: float, victim_nf: int) -> str:
    """Vary the nearest-neighbor coupling and victim drive together."""
    n_lanes, n_stages, vdd = 8, 12, 0.8
    lines = [
        f"* Mixed BSIM4 + BSIM-CMG switching fabric ({n_lanes} lanes x {n_stages} stages + 4 keepers, Cc={cc_f}f, vic_nfin={victim_nf})",
        f"Vbulk vdd_b0 0 {vdd}",
        f"Vfin vdd_f0 0 {vdd}",
        "Rbg0 vdd_b0 vdd_b 0.5",
        "Rfg0 vdd_f0 vdd_f 0.5",
        "Cbg vdd_b 0 20f",
        "Cfg vdd_f 0 20f",
    ]
    for l in range(n_lanes):
        if l in (0, 2):
            lines.append(f"Vin{l} l{l}_s0 0 pulse(0 {vdd} 100p 15p 15p 600p 2n)")
        elif l == 1:
            lines.append(f"Vin{l} l{l}_s0 0 0")
        elif l == 5:
            lines.append(f"Vin{l} l{l}_s0 0 {vdd}")
        elif l in (4, 6):
            lines.append(f"Vin{l} l{l}_s0 0 pulse({vdd} 0 110p 15p 15p 600p 2n)")
        else:
            lines.append(f"Vin{l} l{l}_s0 0 pulse(0 {vdd} {130 + 15 * l}p 20p 20p 600p 2n)")

    ntx = 0
    for l in range(n_lanes):
        for s in range(n_stages):
            inp, mid, out = f"l{l}_s{s}", f"l{l}_m{s}", f"l{l}_s{s + 1}"
            r_w = (180 + 29 * ((l * 7 + s * 13) % 11))
            c_w = 0.5 + 0.12 * ((l * 5 + s * 11) % 7)
            if l in (1, 5) and s == 1:
                lines += [
                    f"Mfn_{l}_{s} {mid} {inp} 0 0 nf l=30n nfin={victim_nf}",
                    f"Mfp_{l}_{s} {mid} {inp} vdd_f vdd_f pf l=30n nfin={victim_nf}",
                ]
                ntx += 2
                r_w = 900
            elif s % 4 == 0:
                w_n = 0.9 + 0.1 * ((l + s) % 4)
                w_p = 1.8 + 0.2 * ((l + s) % 4)
                lines += [
                    f"Mbn_{l}_{s} {mid} {inp} 0 0 nb w={w_n:.2f}u l=180n nrs=1 nrd=1",
                    f"Mbp_{l}_{s} {mid} {inp} vdd_b vdd_b pb w={w_p:.2f}u l=180n nrs=1 nrd=1",
                ]
                ntx += 2
            elif s % 4 == 1:
                nf_n = 4 + ((l + s) % 3)
                nf_p = 6 + ((l + s) % 3)
                lines += [
                    f"Mfn_{l}_{s} {mid} {inp} 0 0 nf l=30n nfin={nf_n}",
                    f"Mfp_{l}_{s} {mid} {inp} vdd_f vdd_f pf l=30n nfin={nf_p}",
                ]
                ntx += 2
            elif s % 4 == 2:
                side = "l4_s2" if (l == 3 and s == 2) else ("l6_s2" if (l == 7 and s == 2) else "vdd_b")
                lines += [
                    f"Mbna_{l}_{s} {mid} {inp} nint_{l}_{s} 0 nb w=1.4u l=180n nrs=1 nrd=1",
                    f"Mbnb_{l}_{s} nint_{l}_{s} {side} 0 0 nb w=1.4u l=180n nrs=1 nrd=1",
                    f"Mbpa_{l}_{s} {mid} {inp} vdd_b vdd_b pb w=1.8u l=180n nrs=1 nrd=1",
                    f"Mbpb_{l}_{s} {mid} {side} vdd_b vdd_b pb w=1.8u l=180n nrs=1 nrd=1",
                ]
                ntx += 4
            else:
                lines += [
                    f"Mfn_{l}_{s} {mid} {inp} 0 0 nf l=30n nfin=4",
                    f"Mfp_{l}_{s} {mid} {inp} vdd_f vdd_f pf l=30n nfin=6",
                ]
                ntx += 2
            lines += [
                f"Rw_{l}_{s} {mid} {out} {r_w:.1f}",
                f"Cw1_{l}_{s} {mid} 0 {c_w:.2f}f",
                f"Cw2_{l}_{s} {out} 0 {c_w * 0.7:.2f}f",
            ]
            if l + 1 < n_lanes and s in (1, 3, 5, 7, 9):
                cval = cc_f if (l in (0, 1, 4, 5) and s == 1) else cc_f * 0.4
                lines.append(f"Cc_{l}_{s} {out} l{l + 1}_s{s + 1} {cval:.2f}f")

    # 4 weak BSIM4 cross-coupled bus-keeper latches on output stages of lanes 0, 2, 4, 6 (16 Tx -> 256 total)
    for l in (0, 2, 4, 6):
        q = f"l{l}_s{n_stages}"
        qb = f"l{l}_kb"
        lines += [
            f"Mk1n_{l} {qb} {q} 0 0 nb w=0.5u l=180n nrs=1 nrd=1",
            f"Mk1p_{l} {qb} {q} vdd_b vdd_b pb w=0.8u l=180n nrs=1 nrd=1",
            f"Mk2n_{l} {q} {qb} 0 0 nb w=0.3u l=360n nrs=1 nrd=1",
            f"Mk2p_{l} {q} {qb} vdd_b vdd_b pb w=0.5u l=360n nrs=1 nrd=1",
            f"Ckb_{l} {qb} 0 0.8f",
        ]
        ntx += 4

    lines += [
        ".model nb nmos (level=54 version=4.8.3 vth0=0.32 u0=0.05 rsh=10)",
        ".model pb pmos (level=54 version=4.8.3 vth0=-0.32 u0=0.025 rsh=10)",
    ]
    lines += [
        ".model nf nmos (level=111 rdsmod=1 rgatemod=1 rgext=5)",
        ".model pf pmos (level=111 rdsmod=1 rgatemod=1 rgext=5)",
        ".tran to=1.6n maxstep=2p rtol=1e-5 atol=1e-8",
        ".measure t_l0_out v(l0_s12) rise=1 level=0.4",
        ".measure v_vic1_pk v(l1_s2) max",
        ".measure v_vic5_min v(l5_s2) min",
        ".measure q_bulk i(Vbulk) integral",
        ".measure q_fin i(Vfin) integral",
        ".end",
    ]
    if ntx != 256:
        raise ValueError(f"expected 256 devices, got {ntx}")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    (HERE / "fabric_coupled.cir").write_text(build_fabric(4.0, 1))
    (HERE / "fabric_shielded.cir").write_text(build_fabric(0.6, 4))
