"""Offline checks. Synthetic values only. Use replay.py with the public cache."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.pdk import ota, skyanalog, skyfamily as sky


def rejects(message, call, *args, **kwargs):
    try:
        call(*args, **kwargs)
    except ValueError as exc:
        if message not in str(exc):
            raise
        return
    raise AssertionError(f'expected {message} from {call.__name__}')


def test_manifest():
    paths = sky._paths(sky.DEVICES, sky.CORNERS)
    pins = [line.split() for manifest in (sky.sky130.MANIFEST, sky.MANIFEST)
            for line in manifest.read_text().splitlines()]
    assert all(re.fullmatch('[0-9a-f]{64}', digest) for digest, _ in pins)
    # The optional diode inputs must leave the MOS-only download unchanged.
    optional = {f'pr/models/corners/{corner}/nonfet.spice' for corner in sky.CORNERS}
    optional.update(sky.sky130.process_file("nfet_05v0_nvt", corner+".corner")
                    for corner in sky.CORNERS)
    optional.update(f'pr/cells/diode_{d}/sky130_fd_pr__diode_{d}.model.spice' for d in sky.JUNCTIONS)
    assert len(paths) == 87 and len(optional) == 18 and optional.isdisjoint(paths)
    analog = {path for corner in skyanalog.CORNERS for path in skyanalog.paths(corner)}
    analog.add('pr/models/parasitics/sky130_fd_pr__model__parasitic__diode_ps2nw.model.spice')
    analog -= set(paths) | optional
    assert len(analog)==24 and len(skyanalog.CORNERS)==9
    assert sorted(paths + list(optional | analog)) == sorted(path for _, path in pins if path.startswith('pr/'))
    assert sky.LOD not in sky._paths(sky.sky130.MODELS, ('tt',))
    rejects('corner', sky._paths, sky.DEVICES, ('fs', 'fs'))
    rejects('corner', sky._paths, sky.DEVICES, ('absent',))
    rejects('device', sky._paths, ('nfet_05v0_nvt',), ('tt',))
    rejects('device', sky._paths, (), ('tt',))


def test_lowering():
    constants = dict(a_diff_1=2., val_mult=.25, dlc_rotweak=-1.)
    zero = {'x_slope_spectre'}
    assert sky._resolve('{3+a_diff_1+dlc_rotweak}', constants, zero) == '4.0'
    assert sky._resolve('{8*val_mult+x_slope_spectre*(y/sqrt(l*w*mult))}', constants, zero) == '2.0'
    assert sky._resolve('{1e-4+1e-4}', constants, zero) == '0.0002'
    rejects('mismatch', sky._resolve, '{0+inactive_slope_spectre*(1)}', constants, zero)
    rejects('unresolved', sky._resolve, '{0+missing_diff}', constants, zero)
    rejects('unsupported', sky._resolve, '{x()}', constants, zero)
    rejects('nonfinite', sky._resolve, '1e9999', constants, zero)


def test_ota():
    # A 20 ns first entry is invalidated by a 10 mV overshoot at 40 ns.
    trace = [(0., .7, .7), (20e-9, 1.1, 1.1), (40e-9, 1.1, 1.11),
             (60e-9, 1.1, 1.1), (140e-9, 1.1, 1.1)]
    sample = ota.raw_edge('rise', trace, 80000, 0)
    assert abs(sample['settling_s'] - 47e-9) < 1e-18
    assert abs(sample['slew_s'] - 12e-9) < 1e-18
    rejects('incomplete', ota.raw_edge, 'rise', trace[:-1], 80000, 0)
    trace[-1] = (140e-9, 1.1, 1.108)
    assert ota.raw_edge('rise', trace, 80000, 0)['settling_s'] is None
    curve = [(25e6 / f, -90.) for f in ota.FREQUENCIES]
    assert abs(ota.summarize_ac('open', curve)['unity_hz'] - 25e6) < 1.e-6
    curve[-1] = (2., -120.)
    rejects('crossing', ota.summarize_ac, 'open', curve)


def test_cache(tmp):
    device = 'pfet_01v8'
    tag = 'sky130_fd_pr__' + device
    entry = sky.sky130.process_file(device, 'tt.corner')
    mismatch = sky.sky130.process_file(device, 'mismatch.corner')
    model = sky._model_path(device, 'tt')
    header = (f'.subckt  {tag} d g s b\n'
              f'm{tag} d g s b {tag}__model l={{l}} w={{w}}\n')
    cards = '\n'.join(f'.model {tag}__model.{n} pmos\n'
                      f'+ lmin=1e-7 lmax=1e-5 wmin={2 - n}e-6 wmax={3 - n}e-6\n'
                      '+ level=54.0 version=4.5 kvth0={0+synthetic_diff}'
                      for n in range(2))
    data = {
        sky.INDEX: (f'.lib tt\n.include "../{entry[3:]}"\n.include "../{mismatch[3:]}"\n'
                    '.include "all.spice"\n.endl\n'),
        sky.ALL: '.option scale=1.0u\n.include "parameters/lod.spice"\n',
        sky.LOD: '.param\n+ synthetic_diff = 0.01\n',
        entry: f'.include "{Path(model).name}"\n',
        mismatch: '* test\n',
        model: header + cards + f'\n.ends {tag}\n',
    }
    pins = {path: sha256(value.encode()).hexdigest() for path, value in data.items()}
    manifest = tmp / 'manifest'
    manifest.write_text(''.join(f'{digest}  {path}\n' for path, digest in pins.items()))
    empty = tmp / 'empty'
    empty.touch()
    with patch.object(sky, 'MANIFEST', manifest), patch.object(sky.sky130, 'MANIFEST', empty):
        def download(url, timeout):
            prefix = f'https://raw.githubusercontent.com/google/skywater-pdk-libs-{sky.REPO}/{sky.REV}/'
            assert url.startswith(prefix)
            return BytesIO(data['pr/' + url[len(prefix):]].encode())

        args = dict(devices=[device], corners=['tt'])
        with patch.object(sky, 'urlopen', side_effect=download):
            rejects('missing', sky.files, tmp, **args)
            assert sky.files(tmp, fetch=True, **args) == pins
        library = sky.library(tmp, 'tt', [device])
        assert f'.bins {tag} ngspice47\n' in library
        assert library.index(f'{tag}.0 pmos') < library.index(f'{tag}.1 pmos')
        assert library.count('level=54 version=4.5 kvth0=0.01') == 2
        (tmp / model).write_text('tampered')
        rejects('wrong SHA256', sky.library, tmp, 'tt', [device])
        rejects('wrong SHA256', sky.files, tmp, fetch=True, **args)
        assert (tmp / model).read_text() == 'tampered'


if __name__ == '__main__':
    test_manifest()
    test_lowering()
    test_ota()
    with TemporaryDirectory() as work:
        test_cache(Path(work))
