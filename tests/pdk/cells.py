"""Offline conversion, elaboration, edit and provenance checks on ASAP7 or SKY130 cell caches."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7.cdl import FLAVORS, VIEWS
from bench.pdk.skyfamily import CORNERS
from models.osdi.build107 import MODULE

FIXTURE = Path(__file__).resolve().parents[2]/'examples/asap7/path.mi'


def run(*command, error=None):
    result = subprocess.run(command, text=True, capture_output=True, timeout=90)
    if error:
        assert result.returncode > 0 and error in result.stderr, (command[:8], result.stderr[:400])
        return
    assert result.returncode == 0 and not result.stderr, (command[:8], result.stderr[:400])
    if result.stdout:
        return json.loads(result.stdout)


def elaborate(pdk, solver, project, flavor, cache):
    cmd = [*pdk, 'cells', '--cache', cache, '--flavor', flavor, project]
    inventory = run(*cmd, '--json')
    folder = 'all-' + flavor
    # Every unused constructor is deferred, so instantiate one of each.
    manifest = run(*cmd, *inventory, '--name', folder, '--json')
    if flavor == 'hd':
        assert len(inventory) == 425
        assert inventory['nand2_1'] == ['A', 'B', 'VGND', 'VNB', 'VPB', 'VPWR', 'Y']
        assert sum(c['schematic']['counts']['m'] for c in manifest['cells'].values()) == 8339
        for cell in ('fill_1', 'conb_1', 'diode_2', 'macro_sparecell'):
            run(*cmd, cell, error='unsupported hd cell')
        run(*pdk, 'cells', project, 'inv_1', '--cache', cache, '--flavor', 'lvt', error='unknown sky130 flavor')
    else:
        assert len(inventory) == 273 and inventory['MUX2x1'] == ['A', 'B', 'S', 'VDD', 'VSS', 'Y']
        mux = manifest['cells']['MUX2x1']
        assert mux['extracted']['source_ports'] == ['VSS', 'VDD', 'S', 'Y', 'B', 'A']
        assert mux['schematic']['counts'] == {'m': 10}
        assert mux['extracted']['counts'] == {'c': 238, 'm': 11, 'r': 195, 'x': 7}
    circuit = []
    for i, (cell, pins) in enumerate(inventory.items()):
        circuit.append('net ' + ', '.join(f'n{i}_{p}' for p in pins))
        connections = ', '.join(f'{p}=n{i}_{p}' for p in reversed(pins))
        circuit.append(f'gate{i} = cells.{cell}({connections})')
    deck = project/'all.mi'
    for view in (('schematic',) if flavor == 'hd' else VIEWS):
        use = f'components cells from "{folder}/{view}.mi"'
        deck.write_text('\n'.join([use, *circuit, 'bias = op()', '']))
        for section in (CORNERS if flavor == 'hd' else ('tt',)):
            run(*solver, 'check', deck, f'cells.process.section={section}')


def edits(pdk, solver, project, cache):
    names = ['MUX2x1', 'INVx1']
    cmd = [*pdk, 'cells', '--cache', cache, project]
    run(*cmd, 'MUX2x9', error='Closest names')
    run(*cmd, *names, *names, error='twice')
    run(*cmd, *names, '--name', '../unsafe', error='single directory name')
    manifest = run(*cmd, *names, '--json')
    run(*cmd, *names, error='already exists')
    assert run(*cmd, 'INVx1', '--flavor', 'rvt', 'MUX2x1', '--verify', '--json') == manifest
    path = project/'path.mi'
    fixture = FIXTURE.read_text()
    path.write_text(fixture.replace('S=select', 's=select'))
    run(*solver, 'check', path, error='missing argument S')
    path.write_text(fixture)
    run(*solver, 'check', path, 'cells.process.section=bogus', error='section bogus')
    run(*solver, 'check', path, 'mux.MN_inv.nfin=5')

    rows = []
    expected = {}
    sequence = ('tt', 'ss', 'ff', 'tt')
    for i, corner in enumerate(sequence):
        value = f' cells.process.section={corner}' if corner != 'tt' else ''
        rows.append(f'{i} ' + (json.dumps(str(path), ensure_ascii=False) if not i else '-') +
                    ' plateau=25ps' + value)
        if corner not in expected:
            expected[corner] = run(*solver, path, 'plateau=25ps', f'cells.process.section={corner}')['results']
    proc = subprocess.run([*solver, '--stream', '--reuse', '--record'], text=True,
                          input='\n'.join(rows)+'\n', capture_output=True, timeout=90)
    assert not proc.returncode, proc.stderr[:500]
    for line, corner in zip(proc.stdout.splitlines(), sequence, strict=True):
        row = json.loads(line)
        assert row['results'] == expected[corner]
        record = row['record']
        assert record['experiment']['model_imports']['cells.process']['section'] == corner
        inputs = {entry['sha256'] for entry in record['inputs']}
        assert {manifest['files']['extracted.mi'], manifest['process_sha256']} <= inputs
    assert len({row['dip']['value'] for row in expected.values()}) == 3

    # An edited library and a matching forged digest cannot attest to one another.
    file = project/'cells-rvt/extracted.mi'
    damaged = file.read_bytes().replace(b'nfin=1', b'nfin=2', 1)
    file.write_bytes(damaged)
    manifest['files'][file.name] = sha256(damaged).hexdigest()
    file.with_name('cells.json').write_text(json.dumps(manifest, indent=2, sort_keys=True)+'\n')
    run(*cmd, *names, '--verify', error='extracted.mi differs')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path)
    parser.add_argument('solver', type=Path)
    parser.add_argument('model', nargs='?', type=Path, help='pinned CMG 107 module for ASAP7')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--all-flavors', action='store_true')
    mode.add_argument('--sky130', action='store_true')
    args = parser.parse_args()
    if args.sky130:
        if args.model:
            parser.error('omit the OSDI module for SKY130')
        kit, solver, flavors = 'sky130', [args.solver], ('hd',)
    else:
        if not args.model or sha256(args.model.read_bytes()).hexdigest() != MODULE:
            parser.error('expected pinned CMG 107 module')
        kit, solver = 'asap7', [args.solver, '--osdi', args.model]
        flavors = FLAVORS if args.all_flavors else ('rvt',)
    pdk = [args.solver, 'pdk']
    with TemporaryDirectory(prefix='cells µ ') as tmp:
        project = Path(tmp)/'design'
        run(*pdk, 'init', kit, project, '--all-corners', '--cache', args.cache, '--json')
        for flavor in flavors:
            elaborate(pdk, solver, project, flavor, args.cache)
        if not args.sky130:
            edits(pdk, solver, project, args.cache)
