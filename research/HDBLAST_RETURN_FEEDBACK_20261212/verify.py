"""Recompute the two radiation streams and test the source and shell energy budgets."""
import argparse
from hashlib import sha256
import json
from math import exp, expm1, isclose, isfinite, sqrt
import os
from pathlib import Path
from subprocess import run
import runpy
import sys
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
PRIOR = "HDBLAST_RESONANT_CAPTURE_20261212"
DEEP = "HDBLAST_DEEP_EMITTER_TRANSPORT_20261210"
PREVIOUS = "HDBLAST_PULSE_STORAGE_20261212"
HOLDOUT = "HDBLAST_EMITTER_INTERFERENCE_20261203/runs/holdout.json"
HANDOFF = "HDBLAST_EMPTY_MODE_PREPARATION_20261204/handoff-results.json"
CORE = "HDBLAST_GRAVITATING_PREPARATION_20261204/core/results.json"
SOURCES = {
    f"{PRIOR}/constant/certificate.py", f"{PRIOR}/live/check.py", f"{PRIOR}/live/results.json", f"{PRIOR}/scan/results.json",
    f"{DEEP}/finite/check.py", f"{DEEP}/native/check.py", HOLDOUT, HANDOFF, CORE,
    f"{PREVIOUS}/field/check.py", f"{PREVIOUS}/independent/check.py",
}
SECTIONS = ("coupled", "rays", "post", "scan")
PREPARATIONS = {"center", "half_positive"}


def read(path):
    return json.loads(path.read_bytes())


def require(test, message):
    if not test:
        raise ValueError(message)


def close(value, expected, name, absolute=2e-9, relative=2e-8):
    if not isfinite(value) or not isclose(value, expected, abs_tol=absolute, rel_tol=relative):
        raise ValueError(f"{name} is {value}, expected {expected}")


def compare(actual, reference, path):
    """Require matching product structure, categorical outcomes and numerical values."""
    require(type(actual) is type(reference), f"{path}: type changed")
    if isinstance(actual, dict):
        require(actual.keys() == reference.keys(), f"{path}: keys changed")
        for key in reference:
            compare(actual[key], reference[key], f"{path}/{key}")
    elif isinstance(actual, list):
        require(len(actual) == len(reference), f"{path}: list length changed")
        for i, (left, right) in enumerate(zip(actual, reference)):
            compare(left, right, f"{path}/{i}")
    elif isinstance(actual, float):
        # Residuals and refinement differences can vary at the solver's error scale.
        diagnostic = any(term in path for term in ("residual", "refinement", "error", "constraint", "_shift", "_change", "adjustment"))
        tolerance = 2e-8 if diagnostic else 2e-12
        if "/fixed/" in path and path.endswith(("/crest", "/gate", "/reversal")):
            # Near the two edges the event location is sensitive to interpolation roundoff.
            tolerance = 5e-8
        if path.endswith("/mass_strip"):
            # This is a conservation residual, also recorded outside max_error in edge.json.
            tolerance = 5e-10
        if path.endswith("/radial_error"):
            # This diagnostic differences nearly coincident radii.
            tolerance = 1e-6
        close(actual, reference, path, absolute=tolerance)
    else:
        require(actual == reference, f"{path}: expected {reference}, got {actual}")


def stage(root):
    research = root/"research"
    study = research/HERE.name
    seen = set()
    for line in (HERE/"inputs.sha256").read_text().splitlines():
        digest, name = line.split("  ")
        require(name in SOURCES and name not in seen, "Unexpected or duplicated input "+name)
        payload = (HERE.parent/name).read_bytes()
        require(sha256(payload).hexdigest() == digest, "Historical SHA-256 mismatch for "+name)
        dest = research/name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(payload)
        seen.add(name)
    require(seen == SOURCES, "Incomplete historical input manifest")
    for section in SECTIONS:
        dest = study/section
        dest.mkdir(parents=True)
        for src in (HERE/section).glob("*.py"):
            (dest/src.name).write_bytes(src.read_bytes())
        require((dest/"check.py").is_file(), "Missing staged solver in "+section)
    for check in ("budget.py", "weakening.py"):
        (study/check).write_bytes((HERE/check).read_bytes())
    return study


def potential(phi):
    """Independent evaluation of both polynomial pieces and the far quadratic."""
    height, width, shoulder = .01272, .0012, .00003
    distance = sqrt(2*height/.0025)
    if phi <= width:
        x = phi/width
        return height*x*x*(3-2*x)
    if phi < width+shoulder:
        x = (phi-width)/shoulder
        return .00125*(distance-shoulder*x**3*(1-x/2))**2
    return .00125*(distance-(phi-width-.5*shoulder))**2


def first_inward_ray(source, duration, a_front, R0, mu0, steps):
    """Follow the leading inward characteristic in the outgoing Vaidya region."""
    from scipy.integrate import solve_ivp

    E0 = source.energy
    beta0 = mu0/(4*E0)+E0/R0**2
    v0 = sqrt(beta0**2-1-R0**2)

    def rhs(s, state):
        R, v, r = state
        E, P = source(s)
        beta = sqrt(1+R*R+v*v)
        mu = 4*E*(beta-E/R**2)
        clock = beta+v-2*E/R**2
        return v, -R-2*E*beta/R**3-beta*P/E, -(1+r*r-mu/r**2)/(2*clock)

    def contact(s, state):
        return state[2]-state[0]

    contact.terminal = True
    ray = solve_ivp(rhs, (0., duration), (R0, v0, a_front), method="DOP853",
                    rtol=3e-13, atol=2e-15, events=contact, max_step=duration/steps)
    require(ray.status == 1 and ray.y[1, -1] > 0, "First inward ray misses the outgoing donor")
    return ray.t[-1]


def clock_bounds(row, density):
    """Along the final outgoing ray the areal radius brackets the clock correction."""
    R, a, E, v = row["R"], row["a"], row["E"], row["v"]
    mu_s, mu_w = row["mu_s"], row["mu"]
    beta = sqrt(1+R*R+v*v)
    close(mu_s, 4*E*(beta-E/R**2), "Donor junction")
    Gs, Gw = R*R+R**4, a*a+a**4
    require(0 < R < a and 0 < mu_s < mu_w < Gs, "Untrapped outgoing mass ordering")
    q_s = beta+v-2*E/R**2
    q_w = row["g"]*a*(1+row["H"]+density)
    require(q_s > q_w > 0, "Clock gradient")
    delta = mu_w-mu_s
    attenuation = 1-q_w/q_s
    require(delta/(Gw-mu_s)-1e-10 <= attenuation <= delta/(Gs-mu_s)+1e-10,
            "Outgoing redshift and mass separation disagree")


def coupling(phi):
    x = phi*1.e6
    return 95*(x*x+.01)**(-.1)/(1+(x/69)**2)


def check_profile(z, source, duration, front):
    """Recover donor energy and surface forcing from the sampled shell history."""
    prev = (-1., -1., 4.7, 0., 0., 0., 0.)
    rows = z["profile"]
    require(len(rows) >= 128 and rows[0][:2] == [0., 0.], "Incomplete profile")
    for point in rows:
        s,t,a,R,offset,j,L,Q,W,ret,absorbed,g,depth,delta,phi,H,u,r,label = point
        s0,t0,a0,W0,ret0,abs0,label0 = prev
        require(s>s0 and t>t0 and a<=a0 and 0<R<a and H<0 and g>0,
                "Input clock reversal, contact or premature turn")
        require(W>=W0 and ret>=ret0 and absorbed>=abs0 and 0<=label0<=label<=s,
                "Energy integrals or return labels decreased")
        require(min(Q,L,u,r,phi,delta,depth)>=-1e-14 and
                depth<=z["peak_depth"]+1e-14 and a-R>=z["min_gap"]-1e-14,
                "Unphysical sampled state")
        if s < z["first_hit"]:
            require(offset>0 and Q==absorbed==label==0., "Premature energy at donor")
        else:
            require(offset<=0 and label>=0, "Return delayed beyond leading edge")
        e = potential(phi)+u*u/2+r
        ms = a**4*(H*H+a**-2-e*(2+e))-delta
        require(0 < ms <= ms+delta < R*R+R**4, "Trapped or negative mass")
        attenuation = -expm1(-depth)
        require(delta/(a*a+a**4-ms)-1e-10 <= attenuation <= delta/(R*R+R**4-ms)+1e-10,
                "Sampled optical bounds")
        bplus = g*a*(1+H+e)*exp(depth)
        beta = (bplus+(1+R*R-ms/R**2)/bplus)/2
        energy = ms/(2*(sqrt(beta**2+ms/R**2)+beta))
        close(energy, source(s)[0]+absorbed, "Reconstructed mass of donor", 1e-7)
        drive = -g*sqrt(source.energy/a**3)*float(source.g@source.state(s)[2:])
        close(j, drive, "Pulse orientation", 2e-12)
        close(L, (j-coupling(phi)*u)**2, "Return power", 2e-12)
        prev = s,t,a,W,ret,absorbed,label
    close(s, duration, "End of emission", 1e-14)
    close(rows[0][2], front["a"], "First ray radius", 1e-14)
    for key, value in zip(("t","a","R","W","returned","absorbed","g","phi","H","u","r","last_label"),
                          (t,a,R,W,ret,absorbed,g,phi,H,u,r,label)):
        close(z[key], value, "Last profile "+key, 1e-14, 1e-12)
    close(delta, z["mu"]-z["mu_s"], "Last profile mass gap", 1e-12)


def verify_coupled(study, results):
    generator = runpy.run_path(str(study.parent/PREVIOUS/"field/check.py"))
    reference = read(study.parent/PRIOR/"live/results.json")
    require(results.keys()==PREPARATIONS, "Reference preparations missing or changed")
    for name, case in results.items():
        source, duration, R0, _, front, mu0 = generator["prepare"](study.parent, name)
        first = first_inward_ray(source, duration, front["a"], R0, mu0, 512)
        close(first, first_inward_ray(source, duration, front["a"], R0, mu0, 128),
              "Front arrival refinement", 1e-12, 0.)
        baseline = reference[name]
        z = case["fine"]
        close(z["first_hit"], first, "Return time", 1e-9)
        require(0 < z["absorbed"] < z["returned"] < z["W"], "Reference energy ordering")
        close(z["E"], source(duration)[0]+z["absorbed"], "Rest energy")
        a, h, r, phi, u = (z[k] for k in ("a","H","r","phi","u"))
        density = r+potential(phi)+.5*u*u
        clock_bounds(z, density)
        require(4.69 < a < front["a"] and h<0 and r>0 and 0<phi<.0012 and u>0,
                "Expected a contracting shell with a climbing field")
        close(h*h+a**-2-z["mu"]/a**4, density*(2+density), "Wall junction", 3e-9)
        close(a**3*density, z["W"]-z["returned"]+z["work"], "Energy balance", 5e-9)
        require(a*z["damping"]-1e-9 <= a**4*r <= front["a"]*z["damping"]+1e-9,
                "The radiation should follow local damping alone")
        require(a*z["returned"] <= z["I"] <= 1.1*front["a"]*z["returned"],
                "Weighted return inconsistent with wall fluence")
        require(0<z["cross"]<4*(mu0-z["mu_s"])*z["peak_depth"] and
                0<z["peak_depth"]<1e-4 and z["mu_s"]>baseline["tail"]["mu"] and
                z["W"]<baseline["tail"]["received"] and
                z["t"]>baseline["pulse"]["last_light"]-baseline["pulse"]["first_light"],
                "Crossing sign, reference comparison or duration")
        errors = z["max_error"]
        require(0<=errors["energy"]<5e-9 and min(errors.values())>=0
                and max(errors.values())<1e-6, "Excess mass or energy residuals")
        check_profile(z, source, duration, front)
        require([case[k]["steps"] for k in ("coarse","medium","fine")]==[2048,4096,8192],
                "Reference grid changed")
        for run in case.values():
            require(0<=run["radial_error"]<4e-6, "Radial null relation")
        for key in ("a","H","phi","u","r","mu","R","v","E","mu_s","g","W","returned","t","absorbed"):
            close(case["medium"][key],z[key],"Resolution check "+key,2e-6,0.)
        require(max(case["coarse"]["max_error"].values())>max(case["medium"]["max_error"].values())>
                max(z["max_error"].values()), "Maximum conservation residual did not fall")
        control = case["retained"]
        require(all(control[k]==0. for k in ("returned","absorbed","cross","peak_depth","I")),
                "Return stream in full retention control")
        for key, old_key in (("a","a"),("H","H"),("u","velocity"),("r","r"),("phi","phi"),
                             ("mu","mu"),("W","received"),("damping","damping"),("work","pressure_work")):
            close(control[key],baseline["tail"][old_key],"Full retention control "+key,5e-9,0.)


def inward_clock(a, R, mu_w, mu_s, p_w, p_d):
    """Return a signal from wall departure to donor absorption along one ray."""
    require(a>R>0 and R*R+R**4>mu_w>mu_s>0 and p_d>p_w>0, "Inward mass or clock ordering")
    lower = (mu_w-mu_s)/(a*a+a**4-mu_w)
    upper = (mu_w-mu_s)/(R*R+R**4-mu_w)
    require(lower-1e-11 <= p_d/p_w-1 <= upper+1e-11, "Inward clock outside optical bounds")


def verify_rays(coupled, rays):
    require(rays.keys()==PREPARATIONS, "Missing characteristic solution")
    for name, case in rays.items():
        z, y, low = coupled[name]["fine"], case["fine"], case["coarse"]
        require(0 < low["steps"] < y["steps"] and 0 < y["min_gap"] and y["min_f"]>0 and
                0 <= min(y["max_error"].values()) and max(y["max_error"].values())<1e-8,
                "Unresolved characteristic strip")
        require(0 < y["first_reply"] < y["y_d_end"] < y["t"] and
                .77 < y["earlier_fraction"] < .82, "Return chronology")
        e = potential(y["phi"])+.5*y["u"]**2+y["r"]
        close(y["a"]**3*e-y["work"], y["W"]-y["returned"], "Separate energy check", 1e-10, 0.)
        clock_bounds(y,e)
        inward_clock(y["a_at_emission"], y["R"], y["mu_at_emission"], y["mu_s"], y["p_w"], y["p_d"])
        for key in ("front_ray", "interior_ray"):
            ray = y[key]
            inward_clock(ray["a"],ray["R"],ray["mu"],ray["mu_s"],ray["p_w"],ray["p_d"])
        # The two numerical methods use unrelated coordinates and resolution parameters.
        for key in ("a","H","phi","u","r","mu","R","v","E","mu_s","g","t","W","returned",
                    "damping","work","absorbed","first_hit","last_label"):
            close(low[key], y[key], name+" ray refinement "+key, 1e-8, 0.)
            tol = (5e-7 if key in ("mu","mu_s") else
                   1e-7 if key=="v" else 4e-8 if key in ("E","W","returned","absorbed","g") else 5e-9)
            close(z[key], y[key], name+" two methods "+key, tol, 0.)


def check_late_budget(budget, eq, late):
    ratio = late["mu_over_a4"]/late["r"]
    fraction = (eq["a"]/late["a"])**4*(eq["r"]/late["r"])
    close(budget["equality_weight"], fraction, "Retained comoving radiation")
    close(budget["ratio"], ratio, "Late mass to radiation", 1e-26)
    require(9e-18 < budget["lower"] < ratio < budget["upper"] < 1.1e-17, "Late mass bound")


def verify_post(coupled, post):
    require(post.keys()==PREPARATIONS, "Missing post-emission reference trajectory")
    for name, series in post.items():
        end = coupled[name]["fine"]
        tail, crest, turn = series["tail"], series["crest"], series["bounce"]
        require(series["status"]=="expanding_at_5000" and series["min_lapse"]>0 and
                0<=series["max_scaled_constraint"]<1e-7 and 0<=series["max_refinement"]<2e-7 and
                0<=series["max_energy_error"]<1e-8 and 0<=series["max_mass_error"]<1e-8,
                "Late evolution failed physical or resolution check")
        for key in ("a","H","phi","u","r"):
            close(tail[key],end[key],"Continuation "+key, 1e-13, 0.)
        close(tail["mu"],end["mu"]+series["mu_adjustment"],"Constraint projection",1e-12,0.)
        require(abs(series["mu_adjustment"])<1e-6 and
                max(map(abs,series["projection"].values()))<2e-5, "Projection sensitivity")
        clock, previous_mass = -1., 0.
        for event in ("tail","crest","gate","bounce","finish","deceleration","equality","late"):
            z = series[event]
            a,h,phi,u,r,e,mu = (z[k] for k in ("a","H","phi","u","r","density","mu"))
            require(min(a,r,e,u,mu)>0 and clock<z["elapsed"] and mu>=previous_mass,
                    "Nonpositive state or event order "+event)
            close(z["V"],potential(phi),event+" potential",1e-16)
            close(e, z["V"]+.5*u*u+r, event+" energy",1e-17)
            close(z["radiation_share"],r/e,event+" radiation share")
            close(z["L"],(coupling(phi)*u)**2,event+" radiation return",1e-36)
            m = mu/a**4
            close(z["mu_over_a4"],m,event+" local mass",1e-31)
            close(h*h+a**-2, m+e*(2+e),event+" late junction",1e-19)
            close(z["acceleration"],e*(2+e)-m-(1+e)*(3*u*u+4*r)-z["L"],
                  event+" acceleration",1e-13)
            if z["elapsed"]<=25.:
                close(a**3*e+z["pressure_work"]+z["returned"], tail["a"]**3*tail["density"],
                      event+" comoving energy",1e-9,0.)
                close(mu-tail["mu"],z["mass_gain"],event+" delivered mass",1e-10,0.)
            clock, previous_mass = z["elapsed"], mu
        close(crest["phi"], .0012, "Crossing the crest", 1e-13)
        close(series["gate"]["phi"], .00123, "Crossing the shoulder", 1e-13)
        close(turn["H"], 0., "Turn", 1e-10)
        require(series["gate"]["H"] < 0 < series["finish"]["H"] and turn["acceleration"]>0 and
                turn["a"]<crest["a"]<tail["a"]<series["finish"]["a"], "Turn geometry")
        h = series["horizon"]
        close(h["donor_mass"],end["mu_s"],"Trapping mass")
        close(h["initial_horizon"]**4+h["initial_horizon"]**2,h["donor_mass"],"Trapping radius")
        require(h["clock_limit"]<h["turn_clock_lower"]<=turn["advanced"] and
                h["speed_cap"] < -end["v"] and h["expanding_mu_over_a4_cap"]<1,
                "Exterior or separation bound")
        weighted = end["I"]+.5*crest["mass_gain"]+(1+.01272)*crest["a"]**4*crest["r"]
        loss = end["returned"]+end["damping"]+crest["returned"]+crest["damping"]
        require(0<weighted<.18816 and 0<loss<.042681 and end["W"]>1.303 and
                loss/end["W"]<.03276, "Crest loss budget")
        close(series["finish"]["elapsed"],25.,"Comparison time")
        close(series["deceleration"]["acceleration"],0.,"End of acceleration",1e-13)
        close(series["equality"]["radiation_share"],.5,"Radiation equality")
        close(series["late"]["elapsed"],5000.,"Late endpoint")
        require(series["late"]["radiation_share"]>.9999, "No radiation dominance")
        check_late_budget(series["late_budget"], series["equality"], series["late"])


def verify_scan(study, coupled, post, scan):
    """Track the original angles and reconstruct the bisections without assuming monotonicity."""
    def check_event(row, status):
        require(row["status"] == status and 0 < row["returned"] < row["W"] and
                0 < row["tail_phi"] < .0012 and row["tail_speed"] > 0 and abs(row["mu_shift"]) < 1e-4,
                "Inconsistent scan tail or event")
        if status == "turned":
            require(0 < row["crest"] < row["gate"] < row["turn"] < 25 and
                    row["kinetic"] > 0 and row["radius"] > 0 and row["H25"] > 0,
                    "Unresolved crossing or turn")
        else:
            require(status == "fell_back" and 0 < row["reversal"] < 25 and
                    0 < row["shortfall"] < .0012-row["tail_phi"], "Unresolved first ascent")

    history = read(study.parent/PRIOR/"scan/results.json")["mixtures"]
    require(len(scan["grid"]) == len(history) == 17, "Incorrect grid length")
    statuses = {"expanding_at_25": "turned", "first_ascent_failed": "fell_back"}
    shifts = []
    for i, (row, old) in enumerate(zip(scan["grid"], history)):
        f = row["factor"]
        require(f == old["factor"] == -1.5+i/4 and row["angle"] == old["angle"], "Launch changed")
        for mode in ("fixed", "coupled"):
            check_event(row[mode], statuses[old["status"]])
            change = row[mode+"_change"]
            require(change.keys() == row[mode].keys()-{"status"} and
                    all(0 <= d < 1e-4 for d in change.values()), "Grid refinement mismatch")
        if row["fixed"]["status"] == "turned":
            advance = row["fixed"]["turn"]-row["coupled"]["turn"]
            require(advance > row["fixed_change"]["turn"]+row["coupled_change"]["turn"],
                    "Turn advance unresolved")
            shifts.append(advance)
        if f in (0, 1):
            name = "center" if f == 0 else "half_positive"
            for k, q in (("W", "W"), ("returned", "returned"), ("tail_phi", "phi"), ("tail_speed", "u")):
                close(row["coupled"][k], coupled[name]["coarse"][q], "Design launch "+k)
            for k, q in (("turn", "elapsed"), ("radius", "a")):
                close(row["coupled"][k], post[name]["bounce"][q], "Design turn "+k, absolute=1e-4)
    require(len(shifts) == 12 and .007 < min(shifts) < max(shifts) < .083, "Turn advances changed")

    for side, start, stop in (("negative", -1., -1.25), ("positive", 1.75, 2.)):
        edge = scan["edges"][side]
        for mode in ("fixed", "coupled"):
            bound = edge[mode]
            inside, outside = start, stop
            require(len(bound["path"]) == 7, "Bisection count")
            for item in bound["path"]:
                f = item["factor"]
                require(f == (inside+outside)/2, "Bisection midpoint")
                check_event(item, item["status"])
                if item["status"] == "turned":
                    inside = f
                else:
                    outside = f
            require(inside == bound["turned"] and outside == bound["fell_back"], "Bisection ends")
        x, y = edge["coupled"]["fell_back"], edge["fixed"]["turned"]
        case = edge["comparison"]
        require(abs(x) < abs(y) and case["factor"] == (x+y)/2, "No separated test launch")
        for level in ("2", "1"):
            event = case["fixed"][level]
            check_event(event, "turned")
            require(event["kinetic"] > 2e-6, "Insufficient fixed crest margin")
        for level in ("2048", "4096", "8192"):
            event = case["coupled"][level]
            check_event(event, "fell_back")
            require(event["shortfall"] > 8e-6, "Insufficient coupled reversal margin")
        close(case["coupled"]["4096"]["shortfall"], case["coupled"]["8192"]["shortfall"],
              "Reversal shortfall", absolute=1e-9)


def verify_results(study, values):
    """Check the stored and freshly computed records with the same tests."""
    verify_coupled(study, values["coupled"])
    verify_rays(values["coupled"], values["rays"])
    verify_post(values["coupled"], values["post"])
    verify_scan(study, values["coupled"], values["post"], values["scan"])


def recompute(study, out):
    """No stored table from this study is available to any solver in the staging tree."""
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    prefix = [sys.executable, "-I", "-B"]
    for check in ("budget.py", "weakening.py"):
        run([*prefix, check, "--research", study.parent], cwd=study, env=env, check=True)
    values = {}
    products = [(s, "check.py", "results.json") for s in SECTIONS]+[("rays", "edge.py", "edge.json")]
    for section, script, filename in products:
        # Downstream solvers may consume only freshly produced tables.
        result = study/section/filename
        require(not result.exists(), "Unexpected previous output "+section)
        run([*prefix, study/section/script, "--research", study.parent, "--output", result],
            cwd=study, env=env, check=True)
        data = read(result)
        compare(data, read(HERE/section/filename), section+"/"+filename)
        values[section if filename == "results.json" else "edge"] = data
        print("Verified "+section+"/"+filename, flush=True)
    verify_results(study, values)
    for section, _, filename in products:
        payload = (study/section/filename).read_bytes()
        key = section if filename == "results.json" else "edge"
        require(json.loads(payload) == values[key], "Product changed during replay")
        (out/section).mkdir(exist_ok=True)
        (out/section/filename).write_bytes(payload)
    print("Authenticated inputs, regenerated tables and physical bounds passed.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, help="New or empty directory for generated records")
    args = parser.parse_args()
    with TemporaryDirectory() as temp:
        root = Path(temp)
        dest = args.output_dir.resolve() if args.output_dir else root/"products"
        dest.mkdir(parents=True, exist_ok=True)
        if any(dest.iterdir()):
            parser.error("--output-dir must be empty")
        copied = stage(root)
        verify_results(copied, {s: read(HERE/s/"results.json") for s in SECTIONS})
        recompute(copied, dest)
