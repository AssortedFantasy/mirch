"""Check waveform partials, charge and delay against fresh forward calculations."""
import math
from pathlib import Path
import sys
import tempfile

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'bench/gradients'))
from experiment import chain, decks, projection_check, solve


def main():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for n,h in ((6,1),(40,2)):
            rows = [solve(['out/sensitivity','--feed',p])[0] for p in decks(tmp,n,h)]
            refs = list(decks(tmp,n,.5,True))
            for widths_only in (True,False):
                score = projection_check(rows,'out/mirch',refs,.002,widths_only)
                if not score[0] <= 1:
                    sys.exit(f'{n} stages widths_only={widths_only} projection {score}, replay {sys.argv}')
            for r in rows:
                for key in ('t','q'):
                    item = r['results'][key]
                    # Scale all currents and all C together. Voltages are
                    # invariant and the supply charge scales by the same factor.
                    predicted = math.fsum(r['parameters'][k]*v for k,v in item['derivatives'].items()
                                          if not k.endswith('.l'))
                    target = 0 if key=='t' else item['value']
                    if abs(predicted-target) > 1e-10*abs(item['value']):
                        sys.exit(f'{key}: simultaneous W,C scaling gave {predicted} expected {target}')

        # A fanout gate has two parallel loads. Copy the output branch into
        # a differential sample and use both pull-up currents in the integral.
        path = root/'fork.cir'
        text = chain(2,True,.25).replace('.end\n','''Mn3 x3 x1 0 0 n w=1.2u l=180n
Mp3 x3 x1 vdd vdd p w=2u l=180n
C3 x3 0 8f
C4 0 x3 7f
.measure sample v(x3,x2) at=1.1n
.end
''')
        path.write_text(text)
        r = solve(['out/sensitivity','--feed',path])[0]
        lines = []
        step = .0002
        for k,v in r['parameters'].items():
            for delta in (-step,step):
                lines.append(f'point{len(lines)} {path} {k}={v*(1+delta):.17g}')
        cases = solve(['out/mirch','--feed','--batch'],input='\n'.join(lines)+'\n')
        for i,(k,v) in enumerate(r['parameters'].items()):
            for key,tol in [('t',2e-14),('q',1e-17),('sample',.0005)]:
                a,b = [x['results'][key]['value'] for x in cases[2*i:2*i+2]]
                centered = (b-a)/(2*step)
                grad = r['results'][key]['derivatives'][k]*v
                if not abs(grad-centered) < tol + .001*abs(centered):
                    sys.exit(f'{key}/{k}: {grad} vs {centered}, replay {sys.argv}')


if __name__ == '__main__':
    main()
