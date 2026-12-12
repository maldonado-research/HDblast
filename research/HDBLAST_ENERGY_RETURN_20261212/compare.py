"""Compare the two methods and test signed work, pressure and the refinement series."""
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent
data=json.loads((ROOT/'results.json').read_text())
independent=json.loads((ROOT/'legacy.json').read_text())
if len(data)!=18:raise ValueError('run count')
for i in '01':
    # No new births. The other calculation integrates transverse momentum analytically.
    for name in ('half','trough','current_zero','end'):
        r=data['old'+i][name]
        q=independent[i]['fine'][name]
        for field,delta in [('s',.20),('returned',2e-6),('electric',4e-7),('D',5e-9),
                            ('potential',.0051),('anisotropy',6e-8),('scalar',4e-6)]:
            if abs(r[field]-q['ds' if field=='s' else field])>=delta:
                raise ArithmeticError((i,name,field))
        if name in ('current_zero','end') and abs(r['returned']-q['returned'])>=6e-9:
            raise ArithmeticError((i,name))
    main=data['primary'+i]
    for key in ('coarse','fine','nodes','launch','joint','earlier'):
        run=data[key+i]
        for event in ('current_zero','end'):
            for field,delta in [('returned',3e-7),('s',.25)]:
                if abs(main[event][field]-run[event][field])>=delta:
                    raise ArithmeticError((i,key,event,field))
    if main['checks']['gap']<.99994:raise ArithmeticError('pressure difference')
    for key in ('primary','dilute','old'):
        run=data[key+i]
        if not run['half']['s']<(52600 if i=='0' else 57000):
            raise ArithmeticError('return time')
        if not (run['current_zero']['returned']>run['end']['returned']
                and abs(run['end']['stored'])<1e-9):
            raise ArithmeticError('energy at the next zero')
    sig=main['current_zero']['returned']-data['dilute'+i]['current_zero']['returned']
    if not 3e-6<sig<3.5e-6:raise ArithmeticError('dephased correction')
print('Independent calculations, sensitivity checks and work fractions agree.')
