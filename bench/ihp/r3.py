"""Bind deterministic IHP R3_CMC process wrappers to their own Verilog-A model."""
import subprocess
from . import analog, build

FOLDER = build.TECH / "verilog-a/r3_cmc"
FILES = {
    "cornerRES.lib": "e0432415be26b0e530ea1acea44000c42d65904b406955464e4a7f97e95bfa2c",
    "resistors_mod.lib": "b79812f31c7b757013a872fe419ad8c1cea3416f77f82826ac3ba34a4506e60d",
}
VA = {
    "r3_cmc.va": "398746f45048a9e075913e85a982258b929c9042257339bf1fc47d7e25303551",
    "r3_cmc_macros.include": "66e1bf0b43495a9c17454a1ac203171db5488edc7e19563f4f645389ba7eebb4",
}
MODULE = "d4013af3efdf732c80fb7f1093b451911a2797349c525bfca256dabcbf14a6ab"
ARM64 = "600d463c90671157d9a1c1934805c0c7bcdbfdae7df7a49c67776490c2456833"
WINDOWS = "957caad855266a1c5a6d49a2412ac6f57e41a2f0599b5bcd0cd72f44934b03ab"
CORNERS = ("res_bcs","res_wcs")


def pins():
    return {str(folder/name):digest for folder,files in ((build.MODELS,FILES),(FOLDER,VA))
            for name,digest in files.items()}


def compile_verified(root, archive, work, *, target=()):
    from tools.models import compiler
    exe = compiler(archive,work)
    for name,digest in VA.items():
        (work/name).write_bytes(build.checked(root/FOLDER/name,digest))
    subprocess.run([exe,"-D__NGSPICE__",*target,"--target_cpu","generic",
                    "-o","r3_cmc.osdi","r3_cmc.va"],cwd=work,check=True,timeout=120)


def library(text, corner):
    values = analog.section(text["cornerRES.lib"],corner,"resistors_mod.lib")
    source = text["resistors_mod.lib"]
    lines = []
    for name in ("rsil","rhigh","rppd"):
        block = source.split(".subckt "+name+" 1 2 bn\n")[1].split(".ends",1)[0]
        params,body = block.split("NR1 1 bn 2 dt ")
        instance,model = body.split(".model rmod_"+name+" r3_cmc")
        if "sw_mman=" not in instance or "a1=a a2=a" not in instance:
            raise ValueError(f"unexpected {name} terminal partition")
        # Mismatch disabled. The header preserves the other public formals.
        # Keep the local thermal unknown, postsim contact correction and
        # the two distributed capacitance partitions on the real descriptor.
        header,*derived = params.splitlines()
        exposed = header.removeprefix(".param ").replace("mm_ok=0 ","")
        lines.append(f".subckt {name} plus minus bn {exposed} postsim=0")
        lines.append(".param extracted={postsim>0}")
        for field in derived:
            if not field or field.startswith("+postsim"):
                continue
            key,term = field.lstrip("+").split("=")
            term = analog.substitute(term,values).replace("(postsim>0)","extracted")
            if key in ("a","p"):
                if term!=f"({key}0>0)*{key}0":
                    raise ValueError("unexpected partition clipping")
                term = f"max({key}0,0)"
            lines.append(f".param {key}={{{term}}}")
        lines += [f"NR1 plus bn minus dt rmod_{name} l={{leff}} w={{weff}} $mfactor={{m}}",
                  "+ a1={a} a2={a} p1={p} p2={p} c1=1 c2=1 trise={trise} sw_et={sw_et}",
                  f".model rmod_{name} osdi module=r3_cmc"]
        for field in model.strip().splitlines():
            key,term = field.lstrip("+").split("=")
            lines.append(f"+ {key}={{{values.get(term,term)}}}")
        lines.append(f".ends {name}")
    return "\n".join(lines)
