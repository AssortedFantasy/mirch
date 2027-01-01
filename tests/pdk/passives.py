"""Check the optional GF180 passive adapter against a local, unmodified cache."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.gf180.passives import CORNERS, NPN, PNP, Passives


def close(a, b):
    assert math.isclose(a, b, rel_tol=2e-14), (a, b)


def check(cache):
    reader = Passives(cache)
    request = dict(res='typical', mim='typical', r_length_m=20e-6, r_width_m=1e-6,
                   c_length_m=20e-6, c_width_m=20e-6)

    def bind(**edits):
        return reader.bind(**(request | edits))

    def reject(**edits):
        try:
            bind(**edits)
        except ValueError:
            return
        raise AssertionError(f'accepted {edits}')

    typical = bind()
    r, c = typical['resistor'], typical['capacitor']
    close(r['total_ohm'], 20786.091302555647)
    close(r['substrate_each_F'], 8.588006936046e-16)
    close(c['total_F'], 618.32e-15)
    # Doubling drawn length leaves both contacts intact. Only the effective
    # length ratio matters for body resistance and both shunts.
    long = bind(r_length_m=40e-6)['resistor']
    ratio = long['effective_length_m'] / r['effective_length_m']
    close(long['body_ohm'], ratio*r['body_ohm'])
    close(long['substrate_each_F'], ratio*r['substrate_each_F'])
    close(long['terminal_each_ohm'], r['terminal_each_ohm'])
    near = bind(r_length_m=20e-6-r['effective_length_m']+1e-16)['resistor']
    assert 0 < near['body_ohm'] < 1e-6
    close(near['total_ohm']-near['body_ohm'], 2*r['terminal_each_ohm'])
    wide = bind(c_width_m=40e-6)['capacitor']
    assert wide['total_F'] == bind(c_length_m=40e-6)['capacitor']['total_F']
    close(wide['area_F'], 2*c['area_F'])
    close(wide['perimeter_F'], 1.5*c['perimeter_F'])
    for corner, sheet, scale in [('ff', 800, .845), ('ss', 1200, 1.155)]:
        assert bind(res=corner)['capacitor'] == c
        assert bind(mim=corner)['resistor'] == r
        close(bind(res=corner)['resistor']['sheet_ohm'], sheet)
        close(bind(mim=corner)['capacitor']['total_F'], scale*c['total_F'])
    # Drawn geometry is unchanged at 125 C. The poly body and the two
    # terminal contacts have distinct temperature coefficients.
    hot = bind(analysis='tran', temp_c=125, bias_v=.8, substrate='bulk')
    assert hot['resistor']['substrate'] == 'bulk'
    close(hot['resistor']['body_ohm'], r['body_ohm']*(1-.0939+.0251))
    close(hot['resistor']['terminal_each_ohm'], r['terminal_each_ohm']*(1-.792+.425))
    c0 = 618.32e-15*(1+.0040604-.00069)
    close(hot['capacitor']['c0_F'], c0)
    close(hot['capacitor']['total_F'], c0*(1-4.5152e-5*.8+9.748e-6*.8**2))
    close(bind(analysis='op', bias_v=-1)['capacitor']['total_F'], 618.32e-15*(1+4.5152e-5+9.748e-6))
    for metal in ('rm1', 'rm2', 'rm3'):
        device = reader.device(metal, 'ss', .002, .5e-6, temp_c=125)
        close(device['total_ohm'], .102*4000*1.333)
    for invalid in [dict(analysis='noise'), dict(temp_c=-273.15), dict(bias_v=math.nan),
                    dict(res='fs'), dict(mim='statistical'),
                    dict(c_width_m=0), dict(r_length_m=1e-12), dict(r_width_m=1e-9),
                    dict(c_width_m=math.inf), dict(c_length_m=math.nan)]:
        reject(**invalid)
    for family in PNP+NPN:
        assert len({reader.bipolar(family,c) for c in CORNERS}) == 3, family

    # Never edit the cache. Reorder equivalent assignments only in memory.
    lines = reader.sections['res']
    index, = (i for i, line in enumerate(lines[:lines.index('.ends ppolyf_u_1k')])
              if line.startswith('rb ') and ' ppolyf_u_1k_body ' in line)
    prefix, value = lines[index].split(' l=r_l w=r_w ')
    lines[index] = prefix + ' ' + value + ' l=r_l w=r_w'
    assert bind() == typical
    reader.sections['res_typical'].append(".lib 'sm141064.ngspice' unexpected")
    reject()


def check_grid(report):
    # Independent expectations for the default fixture. A duplicate row
    # must not compensate for a missing corner or changed frequency.
    mos = ('typical', 'ff', 'ss', 'fs', 'sf')
    passive = ('typical', 'ff', 'ss')
    expected = set(product([20, 22, 24], mos, passive, passive))
    for case in report['cases']:
        side = case['side_um']
        res = case['resistor']['section'].removeprefix('res_')
        mim = case['capacitor']['section'].removeprefix('mimcap_')
        key = (side, case['mos'], res, mim)
        assert key in expected, key
        expected.remove(key)
        low, high = case['points']
        assert (low['frequency_Hz'], high['frequency_Hz']) == (2e6, 12e6)
        assert (abs(complex(*low['gain'])) < .96) == (side == 24 and res == mim == 'ss'), key
        assert (abs(complex(*high['gain'])) > .80) == (side == 20 and res == mim == 'ff'), key
        for point in case['points']:
            for k, limit in [('gain', 1e-10), ('source_A', 1e-13)]:
                assert abs(complex(*point[k])-complex(*point['predicted_'+k])) <= limit, (key, k)
        if 'reordered_passed' in case:
            assert case['reordered_passed'] == case['passed'], key
    assert not expected, expected
    assert [(r['side_um'], r['nominal_passed'], r['passed']) for r in report['summary']] == [
        (20, 5, 40), (22, 5, 45), (24, 5, 40)]


def check_cli(cache, exe):
    # No MOS model or external simulator needed. Drive the plates separately
    # across a negative bias and through zero. Check the actual user command.
    def run(*args, source=None):
        return subprocess.check_output([exe, *args], input=source, text=True, timeout=20)

    with TemporaryDirectory() as tmp:
        path = Path(tmp) / 'plates.cir'
        junction = """.temp 25
V1 a 0 .52
D1 a 0 np_6p0 area=6p pj=10u
.op
.measure current i(V1)
"""
        path.write_text(junction)
        currents = []
        for corner in ('typical', 'ff', 'ss'):
            native = run('pdk', 'gf180', path, '--cache', cache, '--diode', corner)
            assert 'EPSMIN' in native and 'diode_'+corner in native, native
            current = json.loads(run('-', source=native))['results']['current']['value']
            assert current < 0, current
            currents.append(current)
        assert len(set(currents)) == 3, currents
        path.write_text(junction.replace('np_6p0', 'nwp_3p3'))
        failed = subprocess.run([exe, 'pdk', 'gf180', path, '--cache', cache],
                                capture_output=True, text=True, timeout=20)
        assert failed.returncode and 'nonpositive BV' in failed.stderr and not failed.stdout, failed
        # Even a forward local declaration of the rejected sibling must
        # keep its own meaning and stay local in the presence of D1.
        path.write_text(""".subckt demo a
Dlocal a 0 nwp_3p3
.model nwp_3p3 d is=1f
.ends demo
""" + junction)
        native = run('pdk', 'gf180', path, '--cache', cache)
        assert native.count('.model nwp_3p3') == 1
        close(json.loads(run('-', source=native))['results']['current']['value'], currents[0])

        # Nine emitters share a single local card. Changing a different
        # process family must not move the two junction voltages.
        ptat = Path(__file__).resolve().parents[2]/'bench/gf180/ptat.cir'
        for corner, expected in [('typical',.053781280202),('ff',.053750172021),('ss',.053825658381)]:
            native = run('pdk','gf180',ptat,'--cache',cache,'--bjt',corner,'--diode','ss')
            assert native.count('.model vpnp_0p42x10 ') == 1
            result = json.loads(run('-',source=native))['results']
            assert abs(result['delta']['value']-expected) < 1e-9
            assert .75 < result['veb']['value'] < .77

        # Preserve a forward-declared subcircuit even when another
        # fixed-layout family is selected in the same caller.
        source = """.temp 25
Vbias b 0 .68
Vcc c 0 1.8
Xn c b 0 0 vnpn_10x10
Xp b 0 vpnp_5x5
.subckt vpnp_5x5 a b
R1 a b 2k
.ends
.op
.measure ic i(Vcc)
.measure ib i(Vbias)
"""
        path.write_text(source)
        native = run('pdk','gf180',path,'--cache',cache)
        assert 'Xp b 0 vpnp_5x5' in native and 'bjt_typical' in native
        values = json.loads(run('-',source=native))['results']
        assert values['ic']['value'] < -1e-6 and values['ib']['value'] < -.68/2000
        for invalid in ('vnpn_10x10 par=2','vnpn_10x10 dtemp=10','vpnp_10x10'):
            path.write_text(source.replace('vnpn_10x10',invalid))
            failed = subprocess.run([exe,'pdk','gf180',path,'--cache',cache],
                                    capture_output=True,text=True,timeout=20)
            assert failed.returncode and not failed.stdout, failed

        # The tanh part of C(v) is odd about the knee. Injecting
        # area * corner * mean_C * (2*knee) must land at twice the
        # knee even when the return plate moves by a volt.
        for family, corner, scale, mean, target in (
                ('nmoscap_3p3', 'ff', .9, .002003, 1.26),
                ('pmoscap_3p3', 'ss', 1.1, .001998, -1.58)):
            charge = 20e-6*5e-6*scale*mean*target
            path.write_text(f""".temp 85
Vref lo 0 pwl(0 2 1u 3)
Xc hi lo {family} c_length=20u c_width=5u
I1 lo hi pwl(0 0 1u {2*charge/1e-6})
.tran to=1u init=given maxstep=5n rtol=1e-7 atol=1e-10
.measure final v(hi,lo) at=1u
.measure total i(Xc.C_moscap) integral
.end
""")
            native = run('pdk', 'gf180', path, '--cache', cache, '--moscap', corner, '--mim', 'typical')
            for method in ('bdf', 'trap', 'sdirk2'):
                result = json.loads(run('-', 'tran.method='+method, source=native))['results']
                assert abs(result['final']['value']-target) < 2e-7, (method, result)
                assert math.isclose(result['total']['value'], charge, rel_tol=5e-7), (method, result)

        base = """.temp 85
Vlo lo 0 2
Xc hi lo mim_1p5fF c_length=20u c_width=20u
"""
        def resolve(stimulus):
            path.write_text(base + stimulus)
            return run('pdk', 'gf180', path, '--cache', cache)

        ac = resolve("""Vhi hi 0 .8 ac 1
.ac freq=1Meg
.measure current i(Vhi) imag
.end
""")
        v, a, b = -1.2, -4.5152e-5, 9.748e-6
        c0 = 618.32e-15*(1+4.0604e-5*60-6.90e-8*60**2)
        def q(x):
            return c0*(x + a*x**2/2 + b*x**3/3)
        result = json.loads(run('-', source=ac))['results']
        close(result['current']['value'], -2*math.pi*1e6*c0*(1 + a*v + b*v**2))
        plates = json.loads(run('bias', '-', '--json', source=ac))['devices']['Xc.C_cap']['terminals']
        close(plates['p']['q'], q(v))
        close(plates['n']['q'], -q(v))
        tran = resolve("""Vhi hi 0 pwl(0 .8 1u 3 2u 3)
.tran to=2u maxstep=2n
.measure delivered i(Vhi) integral
.end
""")
        result = json.loads(run('--stage-charge', '-', source=tran))['results']
        close(result['delivered']['value'], q(v)-q(1))


def check_biased(report):
    expected = {
        'nominal_0.5um': (True, 'typical', 'typical', 'typical'),
        'nominal_1um': (True, 'typical', 'typical', 'typical'),
        'hot_0.5um': (False, 'ss', 'ss', 'ss'),
        'hot_1um': (True, 'ss', 'ss', 'ss'),
        'return': (False, 'fs', 'ff', 'ss'),
        'poly': (False, 'sf', 'ss', 'ff'),
        **{'moscap_'+cap: (cap == 'ff', 'fs', 'ss', 'ff') for cap in ('ff', 'typical', 'ss')},
    }
    assert report['deadline_s'] == 1.7e-9 and report['cases'].keys() == expected.keys()
    for key, (passed, mos, res, mim) in expected.items():
        row = report['cases'][key]
        assert (row['mos'], row['res'], row['mim']) == (mos, res, mim)
        assert row['moscap'] == (key.removeprefix('moscap_') if key.startswith('moscap_') else None)
        initial = 3 if key == 'return' else .2 if row['moscap'] else .8
        assert row['reference'] == ('reordered' if key == 'poly' else 'original')
        assert row['passed'] == passed
        for engine in ('mirch', 'coarse', 'fine'):
            reading = row[engine]
            assert (reading['edge'] <= 1.7e-9) == passed
            assert abs(reading['initial'] - initial) < 1e-7
            assert abs(reading['edge'] - row['fine']['edge']) <= 1e-12
            assert abs(reading['sense'] - row['fine']['sense']) <= 5e-6
    assert report['cases']['poly']['original']['edge'] < 1.7e-9


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path)
    parser.add_argument('--grid', type=Path, help='report from the default filter sweep')
    parser.add_argument('--mirch', type=Path, help='check pdk gf180, bias, AC and transient charge')
    parser.add_argument('--biased', type=Path, help='report from the biased receiver comparison')
    args = parser.parse_args()
    check(args.cache)
    if args.mirch:
        check_cli(args.cache, args.mirch)
    if args.grid:
        check_grid(json.loads(args.grid.read_text()))
    if args.biased:
        check_biased(json.loads(args.biased.read_text()))
