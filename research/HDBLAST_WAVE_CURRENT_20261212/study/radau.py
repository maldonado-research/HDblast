"""Independent post-switch events for the selected timing comparisons."""
from pathlib import Path
from runpy import run_path
from math import sqrt
import json

HERE=Path(__file__).resolve().parent
check=run_path(str(HERE.parent/'base/research/HDBLAST_GAUGE_HEATING_20261212/checkthermal.py'))['check']


def audit():
    records=[]
    for mix in (0,1):
        trial=json.loads((HERE.parent/f'raw/timing-{mix}-16384.json').read_text())
        for x in [trial['grid'][0],*trial['bisection'][:3],*trial['final_pair']]:
            c=x['cut_to_switch']
            squared=c['u']**2+2*c['r']
            alt=check(dict(c,u=sqrt(squared)),2*c['r']/squared,1000)
            errors={}
            for key in ('turn','lock','reverse','crest'):
                t=x['thermal']['events'].get(key)
                if (t is None)!=(alt[key] is None): raise ArithmeticError('Event mismatch')
                if t is not None: errors[key]=abs(t-alt[key])
            if not errors or max(errors.values())>1e-6 or max(alt['errors'].values())>1e-8:
                raise ArithmeticError((mix,x['delay'],alt,errors))
            records.append(dict(mix=mix,delay=x['delay'],differences=errors,residuals=alt['errors']))
    return dict(comparisons=records,max_event_difference=max(max(r['differences'].values()) for r in records),
                max_residual=max(max(r['residuals'].values()) for r in records))


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
