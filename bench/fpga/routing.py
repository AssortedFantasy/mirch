"""Generate a two-level routing mux with a restored, buffered RC output."""

import sys
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'pdk'))
from networks import Network
from sky130 import PDK, require


@dataclass(frozen=True)
class Sizing:
    switch: str
    first: int
    second: int
    restore: int
    drive_n: int
    drive_p: int


@dataclass(frozen=True)
class Fabric:
    groups: int = 2
    inputs: int = 4
    sections: int = 4
    wire_ohm: float = 120.0
    wire_ff: float = 5.0
    fixed_area_um2: float = 0.0


@dataclass(frozen=True)
class Point:
    corner: str
    supply: float
    temp: int
    load_ff: float


class Sky130(PDK):
    """Checked unit devices, with copy count separate from bin selection."""

    corners: ClassVar = {'tt': (1.80, 25), 'ss': (1.70, 85), 'ff': (1.80, 0)}
    width_um: ClassVar = {'n': 0.65, 'p': 1.0}
    length_um = 0.15

    def device(self, name, pins, channel):
        # Identical isolated rectangular diffusions on all unit devices.
        width = self.width_um[channel]
        area, perimeter = width * 0.25, 2 * (width + 0.25)
        return (
            f'M{name} {" ".join(pins)} {channel} w={width}u l={self.length_um}u '
            f'ad={area}p as={area}p pd={perimeter}u ps={perimeter}u '
            'nrd=0 nrs=0 sa=0 sb=0 sd=0 nf=1'
        )


RISE_PS, FALL_PS, RAMP_PS, STOP_PS = 300, 2800, 80, 5300


def routing(pdk, fabric, size, point, expand=False):
    """One-hot row and column selects. Each unselected row remains driven."""
    name = f'{fabric.groups}x{fabric.inputs}_{size.switch}_{point.corner}'
    net = Network(name, STOP_PS, point.corner, point.supply, point.temp)
    v = point.supply
    net.add(
        f'Vdd vdd 0 {v}',
        f'Vin a 0 pwl(0 0 {RISE_PS}p 0 {RISE_PS + RAMP_PS}p {v} '
        f'{FALL_PS}p {v} {FALL_PS + RAMP_PS}p 0)',
    )
    copies = {'n': 0, 'p': 0}

    def mos(tag, name, d, g, s, count):
        pins = (d, g, s, 'vdd' if tag == 'p' else '0')
        copies[tag] += count
        if expand:
            for i in range(count):
                net.add(pdk.device(name + f'_{i}', pins, tag))
        else:
            net.add(pdk.device(name, pins, tag) + f' m={count}')

    def inverter(name, x, y, n, p):
        mos('n', name + 'n', y, x, '0', n)
        mos('p', name + 'p', y, x, 'vdd', p)

    def switch(name, x, y, on, count):
        mos('n', name + 'n', y, 'vdd' if on else '0', x, count)
        if size.switch == 'tg':
            mos('p', name + 'p', y, '0' if on else 'vdd', x, count)

    # Include launch impedance and its charging energy, exclude these two
    # fixed inverters from the routing cell area.
    inverter('pre', 'a', 'ab', 1, 1)
    inverter('launch', 'ab', 'd', 2, 2)
    copies = {'n': 0, 'p': 0}
    net.add('Rlocal d data 30', 'Clocal data 0 1.5f')
    require(size.switch in ('tg', 'pass'), f'unknown switch {size.switch}')
    for row in range(fabric.groups):
        branch = f'b{row}'
        for col in range(fabric.inputs):
            x = 'data' if row == col == 0 else ('vdd' if (row + col) % 2 else '0')
            switch(f'row{row}_{col}', x, branch, col == 0, size.first)
        net.add(f'Cr{row} {branch} 0 1f', f'Rr{row} {branch} r{row} 20')
        switch(f'sel{row}', f'r{row}', 'mux', row == 0, size.second)
    net.add('Csel mux 0 1f', 'Cinv inv 0 1f')
    inverter('restore', 'mux', 'inv', size.restore, 1)
    if size.switch == 'pass':
        mos('p', 'keeper', 'mux', 'inv', 'vdd', 1)
    inverter('drive', 'inv', 'y', size.drive_n, size.drive_p)
    prev = 'y'
    for i in range(fabric.sections):
        nxt = 'out' if i == fabric.sections - 1 else f'w{i}'
        net.add(
            f'Rw{i} {prev} {nxt} {fabric.wire_ohm / fabric.sections}',
            f'Cw{i} {nxt} 0 {fabric.wire_ff / fabric.sections}f',
        )
        prev = nxt
    net.add(f'Cload out 0 {point.load_ff}f')
    for node in ('a', 'mux', 'inv', 'out'):
        net.pulse(node, node == 'inv')
        net.meter('middle_' + node, f'v({node})', f'at={FALL_PS}p')
    for pct in (20, 80):
        for edge in ('rise', 'fall'):
            net.meter(f'{edge}{pct}', 'v(out)', f'{edge}=1 level={v * pct / 100}')
    net.meter('qdd', 'i(Vdd)', 'integral')
    area_um2 = pdk.length_um * sum(pdk.width_um[k] * n for k, n in copies.items())
    return net, area_um2 + fabric.fixed_area_um2
