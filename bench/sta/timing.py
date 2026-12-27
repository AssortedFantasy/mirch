"""Two negative-unate cells and one NAND2 -> INV path. Internal units are ps and fF."""
from itertools import product
import math
import re
import subprocess


PINS = {'inv': 'A', 'nand2': 'AB'}
SLEWS = (20, 60, 100, 180)
LOADS = (3, 9, 18)
INPUTS = {'x': 70, 'z': 35}
EDGES = ('rise', 'fall')
WIRE = 6

# Each point is keyed by cell, switching input, OUTPUT edge, input slew and load.
POINTS = [(cell, pin, *point) for cell, pins in PINS.items() for pin in pins
          for point in product(EDGES, SLEWS, LOADS)]


def ns_or_pf(row):
    return '"' + ', '.join(str(x/1000) for x in row) + '"'


def liberty(points, caps):
    if points.keys() != set(POINTS):
        raise ValueError('incomplete or unexpected timing grid')
    for key in POINTS:
        point = points[key]
        if any(not math.isfinite(point[k]) or point[k] <= 0 for k in ('delay', 'slew')):
            raise ValueError(f'invalid timing point {key}: {point}')
    lines = [f'''library (mirch_sky130_tt) {{
  delay_model : table_lookup;
  time_unit : "1ns";
  voltage_unit : "1V";
  capacitive_load_unit (1,pf);
  nom_process : 1.0;
  nom_temperature : 25.0;
  nom_voltage : 1.8;
  input_threshold_pct_rise : 50;
  input_threshold_pct_fall : 50;
  output_threshold_pct_rise : 50;
  output_threshold_pct_fall : 50;
  slew_lower_threshold_pct_rise : 20;
  slew_lower_threshold_pct_fall : 20;
  slew_upper_threshold_pct_rise : 80;
  slew_upper_threshold_pct_fall : 80;
  lu_table_template (arc) {{
    variable_1 : input_net_transition;
    variable_2 : total_output_net_capacitance;
    index_1 ({ns_or_pf(SLEWS)});
    index_2 ({ns_or_pf(LOADS)});
  }}''']
    for cell, pins in PINS.items():
        lines.append(f'  cell ({cell.upper()}) {{')
        for pin in pins:
            cap = caps[cell][pin]/1000
            lines.append(f'    pin ({pin}) {{ direction : input; capacitance : {cap}; }}')
        function = '!A' if cell == 'inv' else '!(A & B)'
        lines += ['    pin (Y) {', '      direction : output;', f'      function : "{function}";']
        for pin in pins:
            lines += ['      timing () {', f'        related_pin : "{pin}";',
                      '        timing_sense : negative_unate;']
            for edge in EDGES:
                for key, name in [('delay', f'cell_{edge}'), ('slew', f'{edge}_transition')]:
                    rows = [ns_or_pf(points[cell, pin, edge, s, c][key] for c in LOADS)
                            for s in SLEWS]
                    values = ', \\\n                  '.join(rows)
                    lines += [f'        {name} (arc) {{', f'          values ({values});', '        }']
            lines.append('      }')
        lines += ['    }', '  }']
    return '\n'.join(lines + ['}', ''])


def verilog(pin):
    a, b = ('x', 'z') if pin == 'A' else ('z', 'x')
    return f'''module held (x, z, y);
  input x, z;
  output y;
  wire y1;
  NAND2 U1 (.A({a}), .B({b}), .Y(y1));
  INV U2 (.A(y1), .Y(y));
endmodule
'''


def constraints(pin, launch, load, limit):
    lines = ['read_liberty cells.lib', f'read_verilog {pin}.v', 'link_design held']
    for port, slew in INPUTS.items():
        lines.append(f'set_input_transition {slew/1000} [get_ports {port}]')
        if port not in launch:
            lines.append(f'set_case_analysis 1 [get_ports {port}]')
    lines += [f'set_load {WIRE/1000} [get_nets y1]', f'set_load {load/1000} [get_ports y]',
              f'set_max_delay {limit/1000} -from [get_ports {{x z}}] -to [get_ports y]',
              'report_checks -path_delay max_rise -fields {slew capacitance} -digits 9 -no_line_splits',
              'report_checks -path_delay max_fall -fields {slew capacitance} -digits 9 -no_line_splits']
    return '\n'.join(lines) + '\n'


def weights(axis, x):
    for a, b in zip(axis, axis[1:]):
        if a <= x <= b:
            return ((a, (b-x)/(b-a)), (b, (x-a)/(b-a)))
    raise ValueError(f'{x} outside characterized axis {axis}')


def expected(points, caps, pin, launch, load, edge):
    """Compute bilinear lookups independently of the Liberty writer and reader."""
    def lookup(cell, p, edge, slew, cap):
        grid = list(product(weights(SLEWS, slew), weights(LOADS, cap)))
        return tuple(sum(u*v*points[cell, p, edge, s, c][key] for (s, u), (c, v) in grid)
                     for key in ('delay', 'slew'))

    first_load = caps['inv']['A'] + WIRE
    pins = {'x': pin, 'z': 'B' if pin == 'A' else 'A'}
    first_edge = 'fall' if edge == 'rise' else 'rise'
    arcs = [lookup('nand2', pins[port], first_edge, INPUTS[port], first_load) for port in launch]
    d1, s1 = map(max, zip(*arcs))
    d2, s2 = lookup('inv', 'A', edge, s1, load)
    return {'U1/Y': (first_load, s1, d1, d1), 'U2/Y': (load, s2, d2, d1+d2)}


def read_path(text, expected_rows, edge):
    """Check both cell loads, slews, delays and arrival times, including edge directions."""
    problem = re.search(r'^\s*(?:\[\s*)?(?:error|warning|fatal)\b.*', text, re.I | re.M)
    if problem:
        raise ValueError(problem[0])
    direction = ('v', '^') if edge == 'rise' else ('^', 'v')
    tokens = [line.split() for line in text.splitlines()]
    for name, mark in zip(('U1/Y', 'U2/Y'), direction):
        rows = [row[:4] for row in tokens if row[4:6] == [mark, name]]
        if len(rows) != 1:
            raise ValueError(f'expected one {mark} {name} in OpenSTA report, got {len(rows)}')
        actual = tuple(float(x)*1000 for x in rows[0])
        if not all(math.isclose(a, b, abs_tol=.001)
                   for a, b in zip(actual, expected_rows[name], strict=True)):
            raise ValueError(f'{name} cap/slew/delay/arrival {actual}, expected {expected_rows[name]}')
    outputs = [row for row in tokens if row[3:5] == [direction[1], 'y']]
    if len(outputs) != 1 or not math.isclose(float(outputs[0][2])*1000, actual[-1], abs_tol=.001):
        raise ValueError(f'expected one matching {edge} endpoint at y')
    return actual[-1]


def analyze(sta, folder, pin, launch, load, limit, points, caps):
    name = f'{pin}-{launch}'
    rows = {e: expected(points, caps, pin, launch, load, e) for e in EDGES}
    (folder/f'{name}.tcl').write_text(constraints(pin, launch, load, limit))
    run = subprocess.run([sta, '-no_init', '-exit', name+'.tcl'], cwd=folder, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
    log = folder/f'{name}.log'
    log.write_text(run.stdout)
    if run.returncode:
        raise ValueError(f'OpenSTA exited {run.returncode}, see {log}')
    return {e: read_path(run.stdout, rows[e], e) for e in EDGES}
