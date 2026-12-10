"""Rebuild the deep-emitter transport study from pinned inputs and check the independent solutions."""
import argparse
from hashlib import sha256
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from scipy.integrate import quad
from scipy.optimize import brentq


HERE = Path(__file__).resolve().parent
GEOMETRY = 'HDBLAST_GRAVITATING_PREPARATION_20261204/constraints/results.json'
CORE = 'HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json'
HANDOFF = 'HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json'
DONORS = 'HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json'
EARLY = 'HDBLAST_PULSE_TRIGGERED_RELEASE_20261204/early/results.json'
PARENTS = {GEOMETRY, CORE, HANDOFF, DONORS, EARLY}
SECTIONS = ('ray', 'finite', 'independent', 'native')


def read(path):
    return json.loads(path.read_bytes())


def close(value, target, name, *, absolute=2e-9, relative=3e-8):
    if not math.isfinite(value) or not math.isclose(value, target, abs_tol=absolute, rel_tol=relative):
        raise ValueError(f'{name}: got {value}, expected {target}')


def stage(research):
    """Only Python programs and authenticated parent records go into the fresh checkout."""
    seen = set()
    for line in (HERE/'inputs.sha256').read_text().splitlines():
        digest, name = line.split()
        if name not in PARENTS or name in seen:
            raise ValueError('Unexpected or duplicate input: '+name)
        data = (HERE.parent/name).read_bytes()
        if sha256(data).hexdigest() != digest:
            raise ValueError('Parent file failed SHA-256: '+name)
        dest = research/name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        seen.add(name)
    if seen != PARENTS:
        raise ValueError('Incomplete manifest')
    study = research/HERE.name
    for section in SECTIONS:
        dest = study/section
        dest.mkdir(parents=True)
        for program in (HERE/section).glob('*.py'):
            shutil.copyfile(program, dest/program.name)
    return study


def geometry(research):
    """Reconstruct the common rest slice, source normalization and first null arrival."""
    source = read(research/GEOMETRY)['separate_emitter']
    core, handoff = read(research/CORE), read(research/HANDOFF)
    energy = handoff['retained_energy_unit']
    close(source['energy_per_tube'], energy, 'rest-energy unit', absolute=0., relative=1e-14)
    donors = {r['case']:r for r in read(research/DONORS)['rows'] if
              r['grid']=='oct_mesh' and r['status']=='upper_radius_limit'}
    if set(donors) != {'center','half_positive'}:
        raise ValueError('Missing registered donor angle')
    for name, row in donors.items():
        close(row['U1']+row['U2'], energy, name+' energy split', absolute=1e-13)
        close(row['source_r0'], source['radius'], name+' original radius', absolute=1e-13)
    R = source['maximum_untrapped_radius_full_energy']
    m = source['gap_mass']
    a0 = source['wall_radius']
    # A bare tension-only wall starts at rest; an isolated dust source has zero inner mass.
    close(a0*a0, m, 'resting receiver mass')
    beta = math.sqrt(1+R*R-m/R**2)
    close(math.sqrt(1+R*R)-beta, 2*energy/R**2, 'ordinary source junction', absolute=1e-13)
    rh = math.sqrt((math.sqrt(1+4*m)-1)/2)
    if not rh < R < a0:
        raise ValueError('Receiver or source starts outside the specified order')
    b = math.sqrt(1+rh*rh)
    def tortoise(r):
        return (rh/2*math.log((r-rh)/(r+rh))+b*math.atan(r/b))/(1+2*rh*rh)
    def vacuum(t):
        a = math.sqrt(m-t*t)
        return a, -t/a**2
    def time_rate(t):
        a, _ = vacuum(t)
        return a/(1+a*a-m/a**2)
    def null_cut(t):
        a, _ = vacuum(t)
        # Static time equals the outward optical distance traveled by the first ray.
        return quad(time_rate, 0, t, epsabs=5e-14)[0]-(tortoise(a)-tortoise(R))
    t = brentq(null_cut,0.,math.sqrt(m-rh*rh)*.999,xtol=1e-14)
    a,h=vacuum(t)
    return dict(tau=t,a=a,H=h,R=R,energy=energy,mu=m,omega=core['omega_high1'],
                g0=beta/(a*(1+h)),rh=rh)


def compare(actual, reference, path):
    name = '/'.join(map(str,path))
    if type(actual) is not type(reference):
        raise ValueError('Changed type at '+name)
    if isinstance(reference, dict):
        if actual.keys()!=reference.keys(): raise ValueError('Changed keys at '+name)
        for key in reference:
            compare(actual[key],reference[key],(*path,key))
    elif isinstance(reference,list):
        if len(actual)!=len(reference): raise ValueError('Changed number of items at '+name)
        for i,(a,b) in enumerate(zip(actual,reference)):
            compare(a,b,(*path,i))
    elif isinstance(reference,float):
        close(actual, reference, name)
    elif actual != reference:
        raise ValueError(f'{name}: got {actual}, expected {reference}')


def verify_finite(record, initial):
    fractions=(0.,.01,.1,.5,.9)
    periods=(1,4,8)
    expected={f'N{n}_f{f:g}' for n in periods for f in fractions}
    if record['cases'].keys()!=expected:
        raise ValueError('Missing registered pulse duration or fractional release')
    close(record['omega'],initial['omega'],'registered donor clock',relative=1e-14)
    for name,row in record['cases'].items():
        frac,n=row['fraction'],row['periods']
        if f'N{n}_f{frac:g}'!=name or row['status']!='pulse_complete':
            raise ValueError('Incomplete or mislabeled pulse: '+name)
        for key in ('a','H','tau'):
            close(row['arrival'][key],initial[key],name+' first '+key)
        close(row['redshift_first'],initial['g0'],name+' source to receiver clock')
        close(row['duration'],n*2*math.pi/initial['omega'],name+' donor periods')
        end=row['end']
        E=initial['energy']; r,v,U=end['r'],end['v'],end['source_rest_energy']
        a,h,e,mu=end['a'],end['H'],end['e'],end['mu']
        close(U,E*(1-frac),name+' retained proper energy')
        close(end['source_energy_emitted_per_copy'],E*frac,name+' emitted per source')
        close(end['source_energy_emitted_per_copy']+U,E,name+' source energy budget')
        beta_inside=math.sqrt(1+r*r+v*v)
        beta_gap=math.sqrt(v*v+1+r*r-mu/r**2)
        close(beta_inside-beta_gap,2*U/r**2,name+' unsquared emitter junction')
        close(math.sqrt(a*a*h*h+1+a*a-mu/a**2),a*(1+e),name+' unsquared receiver junction')
        close(row['redshift_last'],(beta_gap+v)/(a*(1+e+h)),name+' final clock ratio')
        absorbed=end['wall_absorbed_energy']
        close(end['wall_comoving_energy'],a**3*e,name+' final wall energy')
        close(a**3*e, absorbed+end['wall_compression_work'],name+' pressure work')
        close(end['wall_radiation_constant'],a**4*e,name+' redshifting radiation')
        close(h-initial['H'],end['wall_smooth_H_change']-end['wall_impulse'],name+' accumulated momentum')
        if min(row[k] for k in ('min_source_lapse','min_wall_lapse','min_radial_separation','min_mass',
                                  'min_outgoing_jacobian'))<=0:
            raise ValueError(name+' leaves ordinary untrapped domain')
        if not h < initial['H'] or a>=initial['a'] or row['redshift_last']<=0:
            raise ValueError(name+' lost the contracting absorbing solution')
        if max(row['errors'].values())>3e-8 or row['refinement_max_endpoint_difference']>3e-8:
            raise ValueError(name+' constraint or refinement failure')
        if frac:
            if not 0 < mu < initial['mu'] or not min(absorbed,e,end['wall_impulse'])>0:
                raise ValueError(name+' failed positive radiation/recoil checks')
            close(row['received_over_total_emitted'],absorbed/(2*E*frac),name+' two-source transfer')
            # Bound tested below assumes the initial receiver is collapsing and the two
            # shells and outgoing congruence remain regular through the pulse.
            cap=E*initial['g0']*frac*(2-frac)
            B0=math.sqrt(1+initial['R']**2-initial['mu']/initial['R']**2)
            if initial['mu']-mu>2*E*B0*frac*(2-frac)+3e-9:
                raise ValueError(name+' exceeds the integrated mass-loss bound')
            if absorbed>cap+3e-9 or row['redshift_last']>initial['g0']*(1-frac)+3e-9:
                raise ValueError(name+' exceeds the pulse energy or frequency bound')
        else:
            close(mu,initial['mu'],'no-emission mass control')
            close(e,0.,'no-emission density control')
            close(a*a+end['tau']**2,initial['mu'],'analytic empty-wall continuation')
            close(h,-end['tau']/a**2,'analytic empty-wall expansion')

    window=record['exterior_window']
    if window.keys() != {f'N{n}_f0.99' for n in periods}:
        raise ValueError('Missing high-release exterior-window control')
    for n in periods:
        source=window[f'N{n}_f0.99']['source']
        receiver=window[f'N{n}_f0.99']['receiver']
        r=source['source_r']
        close(source['source_lapse'],1+r*r-source['mass_on_last_cut']/r**2,'source lapse at last cut')
        close(source['remaining_energy'],initial['energy']*.01+source['remaining_pulse_energy'],
              'remaining 99% pulse plus unconverted rest energy')
        if n==1:
            if source['status']!='pulse_complete' or receiver['status']!='pulse_complete':
                raise ValueError('Fast 99% release lost full exterior support')
            close(source['elapsed_duration_fraction'],1.,'full high-release pulse duration')
        else:
            if source['status']!='first_marginal_sphere' or receiver['status']!='near_null_chart_edge':
                raise ValueError('Lost incomplete high-release exterior control')
            if not 0 < receiver['elapsed_duration_fraction'] < source['elapsed_duration_fraction'] < 1:
                raise ValueError('Near-null guard must occur before first source marginal sphere')
            if source['remaining_pulse_energy']<=0:
                raise ValueError('Expected positive unpropagated energy beyond the marginal sphere')
            close(source['b'],0.,'source marginal outgoing Jacobian')
            close(source['source_lapse'],0.,'marginal source radius')


def verify_ray(ray, finite, initial):
    close(ray['earliest']['tau'],initial['tau'],'ray-map null front')
    close(ray['earliest']['g'],initial['g0'],'ray-map initial clock ratio')
    close(ray['source_energy'],initial['energy'],'tracer source energy')
    close(ray['horizon']['source_radius'],initial['rh'],'source horizon')
    close(ray['horizon']['receiver_radius'],initial['rh'],'receiver horizon')
    close(ray['horizon']['tau']**2+initial['rh']**2,initial['mu'],'receiver horizon clock')
    close(ray['shallow_null_control']['tau']*ray['shallow_null_control']['delay_ratio'],
          initial['tau'],'shallow/deep proper-time comparison')
    for s in [*ray['samples'],ray['horizon']]:
        close(s['g']**2,s['total_luminosity_ratio'],'clock dilation in luminosity')
        close((s['source_radius']/s['receiver_radius'])**3*s['g']**2,
              s['local_flux_ratio'],'areal dilution of local flux')
        close(s['receiver_radius']**2+s['tau']**2,initial['mu'],'vacuum wall radius and clock')
    if max(ray['checks'].values())>3e-8:
        raise ValueError('Ray integration or signed-root check failed')
    control=finite['cases']['N8_f0']
    s=next(row for row in ray['samples'] if math.isclose(row['sigma'],control['source_tau']))
    close(s['tau'],control['end']['tau'],'tracer and zero-flux receiver clocks')
    close(s['g'],control['redshift_last'],'tracer and zero-flux frequency transfer')
    steady=ray['eight_period_flat_luminosity']
    close(steady['total_energy_fraction'], steady['receiving_clock_integral'],'two tracer fluence integrals')
    close(steady['receiver_duration'],s['tau']-initial['tau'],'eight-period tracer duration')
    if not s['g'] < steady['total_energy_fraction'] < initial['g0']:
        raise ValueError('Averaged tracer energy transfer outside the measured interval')


def verify_pressure(finite, initial):
    """Differentiate the junction independently with four isotropic pressures at fixed cuts."""
    radius=initial['R']
    B0=math.sqrt(1+radius**2-initial['mu']/radius**2)
    mass_floor=initial['mu']-2*initial['energy']*B0
    a1=initial['a']
    if initial['H']>=0 or not 0<a1**2<2*mass_floor:
        raise ValueError('General-pressure no-turnaround hypotheses failed')
    limit=(a1**2-2*mass_floor)/a1**4
    close(limit,-.31636746154,'uniform upper bound on dH/dtau')
    profile=finite['cases']['N8_f0.9']
    def friedmann(a,e,mu):
        return e*(2+e)+mu/a**4-1/a**2
    for index in (8,16,24):
        cut=profile['trace'][index]
        a,h,e,mu=(cut[k] for k in ('a','H','e','mu'))
        r,z,g=(cut[k] for k in ('r','z','redshift'))
        E=initial['energy']*(1-cut['emitted_fraction'])
        power=140*profile['fraction']*initial['energy']*z**3*(1-z)**3/profile['duration']
        # Solve the source junction for beta_i, taking the contracting velocity.
        beta_inner=(mu+4*E**2/r**2)/(4*E)
        v=-math.sqrt(beta_inner**2-1-r**2)
        B=beta_inner+v-2*E/r**2
        close(h*h,friedmann(a,e,mu),'pressure test cut constraint')
        for P in (0.,power):
            F=2*P*g*g/a**3
            mass_rate=-4*P*B*g
            close(mass_rate,-2*F*a**4*(1+e+h),'single-gap mass rate from two-face flux')
            for ratio in (-1.,0.,1/3,1.):
                pressure=ratio*e
                density_rate=-3*h*(e+pressure)+F
                rate=1/a**2-3*(1+e)*(e+pressure)-2*mu/a**4-F
                dt=1e-6
                forward=friedmann(a+dt*a*h,e+dt*density_rate,mu+dt*mass_rate)
                backward=friedmann(a-dt*a*h,e-dt*density_rate,mu-dt*mass_rate)
                close((forward-backward)/(4*dt*h),rate,'finite difference of isotropic pressure identity')
                if rate>limit or not mass_floor<=mu or not 0<a<=a1 or e+pressure<0:
                    raise ValueError('General-pressure contraction bound violated')


def verify_independent(record, finite, initial):
    cases = {(r['periods'],r['fraction']):r for r in record['rows']}
    if len(cases)!=len(record['rows']) or {f'N{n}_f{f:g}' for n,f in cases}!=finite['cases'].keys():
        raise ValueError('Independent solver did not repeat every primary pulse')
    for (periods,frac),row in cases.items():
        name=f'N{periods}_f{frac:g}'
        end=finite['cases'][name]['end']
        for independent_key, direct_key in [('wall_fluence','wall_absorbed_energy'),
                                             ('wall_H','H'),('last_wall_proper_time','tau'),
                                             ('mu','mu'),('wall_density','e'),('source_speed','v')]:
            close(row[independent_key],end[direct_key],name+' independent '+independent_key)
        if min(row['sampled_minima'].values())<=0 or max(row['max_budget_errors'].values())>3e-8:
            raise ValueError(name+' failed independent chart, energy or momentum checks')
    if max(record['max_primary_discrepancies'].values())>3e-8:
        raise ValueError('Direct and independent integration disagree')
    checks=record['fast_pulse_checks']
    if [c['fraction'] for c in checks]!=[.5,.9]:
        raise ValueError('Missing fast-pulse limiting cases')
    E,R,Z=initial['energy'],initial['R'],initial['g0']
    B=math.sqrt(1+R**2-initial['mu']/R**2)
    for check in checks:
        f=check['fraction']
        transferred=E*Z*f*(2-f)
        target=check['target']
        close(target['wall_fluence'],transferred,'zero-duration fluence')
        close(target['last_ray_redshift'],Z*(1-f),'zero-duration redshift')
        close(target['mu'],initial['mu']-2*E*B*f*(2-f),'zero-duration gap mass')
        close(target['wall_H'],initial['H']-transferred/initial['a']**3,'zero-duration receiver recoil')
        close(target['source_speed'],math.sqrt(1+R*R)*math.sinh(math.log1p(-f)),'zero-duration source kick')
        levels=check['refinements']
        if [l['periods'] for l in levels]!=[1/4,1/16,1/64,1/256]:
            raise ValueError('Wrong fast-pulse convergence sequence')
        for previous, current in zip(levels,levels[1:]):
            for key,value in current['errors'].items():
                if not .21 < value/previous['errors'][key] < .30:
                    raise ValueError('Failed approach to instantaneous limit: '+key)


def verify_native(result, initial, research):
    E,Z,a,m=initial['energy'],initial['g0'],initial['a'],initial['mu']
    duration=4*math.pi/initial['omega']
    close(result['source_duration'],duration,'native two-period proper duration')
    close(result['source_energy'],E,'native source energy')
    close(result['source_omega'],initial['omega'],'native donor frequency')
    first=result['timing']
    close(first['front'],initial['tau'],'native arrival')
    close(first['radius_at_front'],a,'native receiver radius at first light')
    early=read(research/EARLY)['early_starts']
    deadlines={f'{name}_{op}':row['local_sheet'] for name,run in early.items()
               for op,row in run['operators'].items()}
    if first['deadlines'].keys()!=deadlines.keys():
        raise ValueError('Missing archived early-time comparisons')
    for name,ref in deadlines.items():
        tested=first['deadlines'][name]
        t=ref['time']
        close(tested['old_wall_event'],t,name+' archived event clock')
        close(tested['old_incident_fluence'],ref['received_gross_fluence'],name+' archived fluence')
        close(tested['deep_front_to_old_event'],initial['tau']/t,name+' timing ratio')
        foot=tested['minimum_launch_radius_for_deadline']
        if not initial['R']<foot<math.sqrt(m) or not 0<t<initial['tau']:
            raise ValueError(name+' failing causal-order comparison')
        local_max=m/(2*(math.sqrt(1+foot**2)+math.sqrt(1+foot**2-m/foot**2)))
        close(tested['maximum_energy_at_deadline'],local_max,name+' early radius energy cap')
        close(tested['max_gravitating_conversion'],local_max/E,name+' converted energy fraction')
    bounds=result['bound']
    B=math.sqrt(1+initial['R']**2-m/initial['R']**2)
    minimum_mass=m-2*E*B
    Cmax=a*E*Z
    share_max=2*Cmax/(2*Cmax+minimum_mass)
    close(bounds['source_B0'],B,'initial source Doppler factor')
    close(bounds['front_g'],Z,'front energy transmission')
    close(bounds['mass_lower_bound'],minimum_mass,'minimum gap mass')
    close(bounds['full_budget_deposition_supremum'],E*Z,'full proper energy budget bound')
    close(bounds['half_budget_deposition_supremum'],.75*E*Z,'half proper energy budget bound')
    close(bounds['maximum_linear_radiation_share'],share_max,'linear wall radiation share cap')
    if not (minimum_mass>0 and max(bounds['pressure_coefficient'],bounds['source_coefficient'])<1 and
            bounds['attraction_margin']>0 and bounds['attraction_derivative_at_source']<0):
        raise ValueError('Lost sharp-bound benchmark assumptions')
    donors={r['case']:r for r in read(research/DONORS)['rows'] if
            r['grid']=='oct_mesh' and r['status']=='upper_radius_limit'}
    expected={f'{shape}_{f:g}' for shape in donors for f in (.01,.5,.9)}
    if result['cases'].keys()!=expected:
        raise ValueError('Missing native donor or nonzero release')
    for name,row in result['cases'].items():
        donor,frac_text=name.rsplit('_',1)
        f=float(frac_text)
        close(row['angle'],donors[donor]['angle_radians'],name+' archived angle')
        close(row['fraction'],f,name+' assigned fraction')
        end=row['endpoint']
        spent=row['emitter_energy_emitted']
        D=row['wall_absorbed_energy']
        actual=spent/E
        cap=E*Z*actual*(2-actual)
        C=end['a']**4*end['e']
        share=2*C/(2*C+end['mu'])
        if not (0 < actual <= f+1e-12 and 0<D<=cap+2e-9 and 0<share<=share_max and
                minimum_mass<=end['mu']<m and 0<row['frequency_ratio_at_tail']<=Z*(1-actual)+2e-9):
            raise ValueError(name+' violates native energy bounds')
        close(spent+end['source_rest_energy'],E,name+' remaining energy')
        close(row['total_emitted_both_faces'],2*spent,name+' available proper energy')
        close(row['transfer_efficiency'],D/(2*spent),name+' two-face transfer efficiency')
        close(end['wall_comoving_energy'],D+end['wall_compression_work'],name+' native compression work')
        close(end['wall_absorbed_energy'],D,name+' reported absorbed energy')
        close(row['finite_pulse_cap'],cap,name+' bound with actual released fraction')
        close(end['wall_radiation_constant'],C,name+' radiation coefficient')
        close(row['linear_radiation_share'],share,name+' post-pulse linear radiation composition')
        if row['source_energy_closure']>1e-12 or row['endpoint_refinement_error']>2e-8:
            raise ValueError(name+' native accuracy check failed')
        stamp=row['proper_time_quantiles']
        emitted=[stamp[q]['emission_proper_time'] for q in ('0.1','0.5','0.9')]
        received=[stamp[q]['reception_proper_time'] for q in ('0.1','0.5','0.9')]
        if not (0<emitted[0]<emitted[1]<emitted[2]<duration and
                initial['tau']<received[0]<received[1]<received[2]<end['tau']):
            raise ValueError(name+' invalid received or emitted energy chronology')
        tail=row['four_period_extension']
        if f==.9:
            if not (tail['status']=='near_null_chart_edge' and duration<tail['source_tau']<2*duration and
                    tail['wall_tau']>end['tau'] and tail['wall_absorbed_energy']>=D-2e-9):
                raise ValueError(name+' missing four-period chart-edge control')
        elif tail is not None:
            raise ValueError(name+' unexpected four-period control')


def produce(study, section, research, output, extra=()):
    record=output/section/'results.json'
    record.parent.mkdir(exist_ok=True,parents=True)
    command=[sys.executable,'-I','-B',study/section/'check.py','--research',research,'--output',record,*extra]
    single_thread=dict(os.environ, OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    print('Rebuilding '+section,flush=True)
    subprocess.run(command,cwd=study.parent.parent,env=single_thread,check=True)
    result=read(record)
    compare(result,read(HERE/section/'results.json'),(section,))
    return result


def run(output, temp):
    research=temp/'research'
    study=stage(research)
    initial=geometry(research)
    ray=produce(study,'ray',research,output)
    finite=produce(study,'finite',research,output)
    verify_ray(ray,finite,initial)
    verify_finite(finite,initial)
    verify_pressure(finite,initial)
    independent=produce(study,'independent',research,output,('--primary',output/'finite/results.json'))
    verify_independent(independent,finite,initial)
    native=produce(study,'native',research,output)
    verify_native(native,initial,research)
    print('All four sections and physical cross-checks passed.',flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,help='An empty directory for the four fresh records')
    args=parser.parse_args()
    with TemporaryDirectory() as tmp:
        temp=Path(tmp)
        output=args.output_dir.resolve() if args.output_dir else temp/'results'
        output.mkdir(parents=True,exist_ok=True)
        if any(output.iterdir()):
            parser.error('--output-dir must be empty')
        run(output,temp)
