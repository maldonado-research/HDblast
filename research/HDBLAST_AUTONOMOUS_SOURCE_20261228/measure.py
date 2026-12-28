"""Measure both source responses at equal source age and equal receiver size."""
from pathlib import Path
import sys
import numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0,str(Path(__file__).resolve().parent))
from source import solve, Material

def simulate(cells=640):
    law = Material()
    time = np.linspace(0,.52,261)
    radius = np.linspace(2,5.2,321)
    by_time = [time]
    by_size = [radius]
    for spring in (0,200):
        for eta in (0.,.05):
            z = solve(cells,13*cells,law,spring,eta)
            assert min(np.diff(z['R']))>0 and z['R'][-1]>radius[-1]
            for k in ('s','J','V','Q'):
                by_time.append(CubicSpline(z['time'],z[k])(time))
            by_size.append(CubicSpline(z['R'],z['rho'])(radius))
    return np.array(by_time).T, np.array(by_size).T

if __name__=='__main__':
    t,r = simulate()
    dest = Path(__file__).resolve().parent
    labels = ('soft_zero','soft_echo','stiff_zero','stiff_echo')
    for frame,key,fields,name in [(t,'source_age',('s','J','U','charge'),'source.csv'),
                                  (r,'receiver_radius',('density',),'wall.csv')]:
        header = ','.join([key]+[f'{f}_{model}' for model in labels for f in fields])
        target = dest/name
        if sys.argv[1:]==['--write']:
            np.savetxt(target,frame,delimiter=',',header=header,comments='',fmt='%.14g')
        saved = np.loadtxt(target,delimiter=',',skiprows=1)
        assert np.allclose(frame,saved,rtol=5.e-9,atol=1.e-11)
        print('Checked',name,frame.shape)
    print('Response at 4.5',*(100*(r[250,i+1]/r[250,i]-1) for i in [1,3]))
