"""Validate the data and bounds or replay one launch and both post-pulse methods."""
from pathlib import Path
from math import isclose, log
import json
import runpy
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
model = runpy.run_path(str(HERE/'study.py'))
late = runpy.run_path(str(HERE/'late.py'))
box = runpy.run_path(str(HERE/'box.py'))['box']
minimum = runpy.run_path(str(HERE/'evolve.py'))['minimum']
data = json.loads((HERE/'results.json').read_text())


def require(condition,detail):
    if not condition:
        raise ArithmeticError(detail)


def outcome(f,l):
    if l is None or l>1 or (f==1 and l==1):
        return 'expanded'
    return 'locked' if l<=.75 else 'recollapsed'


def validate():
    model['driver']['solver']()
    late['certify']()
    require(set(data)=={model['key'](*job) for job in model['grid']()},'grid')
    controls = json.loads((model['driver']['OLD']/'8192.json').read_text())
    for name,row in data.items():
        t,f,l = row['tail'],row['f'],row['rate']
        n = t['steps']
        require(name==model['key'](n,int(f),l) and t['eta']==-1 and t['energy']==.01,name)
        require(t['status']=='closed' and t['final_power']<1.e-18 and
                min(t['min_gap'],t['min_control'])>0 and t['min_rad']>=-1e-12,name)
        eps = {2048:3.1e-5,4096:5.2e-6,8192:1.e-6,16384:2.2e-7,32768:7.e-8}[n]
        require(max(t['max_error'].values())<eps and t['radial_error']<2.4e-5,name)
        require(4.699<t['a']<4.7 and .013<-t['H']<.014 and 9.42<t['mu']<9.47
                and 4.69<t['R']<4.7 and .58<-t['v']<.66 and 9.4<t['mu_s']<=t['mu'],name)
        if n==8192 and l is None:
            match, = [v['tail'] for v in controls if v['group']=='reference' and v['eta']==-1 and v['f']==f]
            for k in ('H','a','u','phi','r','mu','W','returned','closure'):
                require(isclose(t[k],match[k],rel_tol=1e-10,abs_tol=1e-15),(name,k))
        for method in ('adjust_mass','adjust_H'):
            v = row[method]
            expected = outcome(f,l)
            if (n,f,l,method)==(2048,0,1,'adjust_H'):
                expected='expanded'
            require(v['outcome']==expected and v['min_exterior']>0 and v['max_error']<1e-7,name)
            require(0<v['crest']<v['gate']<.2 and t['mu']+v['mu_correction']>9.42,name)
            if expected=='expanded':
                require(v['turn']<v['wide']<v['late']==5000. and v['share']>.99996
                        and v['Q']>1.52e15 and 'stop' not in v,name)
            elif expected=='locked':
                require('turn' not in v and 0<v['floor']<v['margin']<v['lock'],name)
            else:
                require(v['turn']<v['stop']<v['margin']<v['lock'] and
                        v['radius']<v['max_radius'],name)
        if n<8192:
            continue
        e=row['events']
        require(row['second']['max_log_error']<1e-7 and max(row['comparison'].values())<2e-6,name)
        require(e['cut']['margin']>0 and e['cut']['floor']<0 and e['gate']['u']>0,name)
        for event in e.values():
            h2 = event['density']*(2+event['density'])+event['m']-event['a']**-2
            require(abs(h2-event['H']**2)<1e-10,name)
            if 'floor' in event:
                val,d = minimum(event['a']**-2,event['mu'],
                                                               event['density']-event['r'],event['r'])
                require(abs(val-event['floor'])<1e-12 and abs(d-event['minimizer'])<1e-12,name)
        if 'late' in e:
            late['check'](row)
            require(all(e['late'][key]['passes_adiabatic_50um']
                        for key in ('radiation','store','material')),name)
        else:
            require(e['lock']['H']<0 and e['lock']['floor']>0 and e['margin']['floor']>0,name)
            if 'turn' not in e:
                box(e['margin'])
            if 'positive' in e:
                require(e['positive']['floor']>0 and e['positive']['H']<0,name)


def compare(ref,out):
    for m in ('adjust_H','adjust_mass'):
        x,y = ref[m],out[m]
        require(x['outcome']==y['outcome'] and x.keys()==y.keys(),m)
        for k in x:
            if k=='outcome':
                continue
            if k=='max_error':
                require(y[k]<1e-7,k)
            else:
                require(isclose(x[k],y[k],rel_tol=2e-5,abs_tol=1e-8),(k,x[k],y[k]))
    for k in ('a','H','mu','r','phi','x','u','closure','W','returned'):
        require(isclose(ref['tail'][k],out['tail'][k],rel_tol=1e-7,abs_tol=1e-16),k)
    if 'second' in out:
        require(max(out['comparison'].values())<2e-6 and out['second']['max_log_error']<1e-7,'second')
        if 'late' in out['events']:
            late['check'](out)


if __name__=='__main__':
    validate()
    for name in sys.argv[1:]:
        with TemporaryDirectory() as tmp:
            dest = Path(tmp)
            for subdir in ('pulse','runs'):
                (dest/subdir).mkdir()
            job, = [case for case in model['grid']() if model['key'](*case)==name]
            model['build']((dest,job,False))
            compare(data[name],json.loads((dest/'runs'/(name+'.json')).read_text()))
    print('Verified',len(data),'records and',len(sys.argv)-1,'fresh replays')
