"""Tail energy, rigorous conditional wall comparisons and numerical late evolution."""
import argparse
from fractions import Fraction as F
import json
from math import sqrt
from pathlib import Path
import runpy


A, D, A0 = F(".01272"), F(".0012"), F("4.7")
LOSS = F(".00000195")
EPS = F(".9781151496823585")/2-F(".01")
SCALE = 10**13


def require(ok, what):
    if not ok:
        raise ArithmeticError(what)


def down(x):
    return F((x*SCALE)//1, SCALE)


def up(x):
    return -down(-x)


def check_ascent():
    """All inequalities are rational. See cost.md for the comparison intervals."""
    for x, bound in ((1040, F(".011")), (1200, F(".0062"))):
        # Drop the positive regularization in b^2, raise to the fifth power.
        require((95**2 / (1+F(x,69)**2)**2)**5 < x**2*bound**5, "Port bound")
    t, h = F(".08"), F(".02")
    a, u, r, m, b = F("4.69"), F(".039"), F(".000128"), F("9.611"), F(".011")
    dx = D-F(".00104")
    integ = dx*u
    require(F("4.699")-A0*h*t > a and F(".00012")+integ+4*t*h*r < r
            and F("9.61")+2*A0**4*(1+2*h)*b*integ < m and A+u*u/2+r < h,
            "Ascent box")
    low = 1/A0**2-2*m/a**4-(1+h)*(3*u*u+4*r)-b*u*u
    require(low > 0 and t/a**2 < F(".013"), "Ascent contraction")
    slow = F(".00365")
    require((1+b)*integ + slow**2/2 < F(".000013")
            and dx/slow < F(".044") and F("4.699")-A0*F(".0143")*F(".044") > F("4.696"),
            "Crossing")
    x0 = F(".00104")/D
    require(3*A*F(".011")**2 < F(".000005")
            and 6*A*x0*F(".011")/D > F(".60") and u/F(".60") < t,
            "Reversal")
    k, d = A*(2+A), F("3.97")
    e = A+u*u/2+r
    emax = e*(A0/d)**6
    require(2*k*d*d < 1 and d*d-k*d**4 < F("9.42") and 1/(4*k) < d*d
            and emax*(2+emax) < F(".30")**2, "Contraction to an assumed turn")
    c = F(".26")
    dist = D-F(".00106")
    require(2*A*(1+2*x0) > c*c and 9*D/c < t
            and (1-3*h)*c*F(".99")*dist**2/(2*D) > LOSS,
            "Minimum dissipation")


def prove_turn(h, u, m):
    """Outward rounded rational recursion until the upper bound on -H is negative."""
    a, r = F("4.696"), F(".000128")
    dt, b = F(".01"), F(".0062")
    require(2*A*F(".0025") < F(".008")**2 and 6*F(".0171") < 3
            and 2*A/F(".0025") > 9, "Downhill force and distance")
    least = F(1)
    for n in range(1,601):
        require(0 <= h < F(".015") and F(".008")/F(".955") <= u <= F(".0171"),
                "Bootstrap rates")
        an = down(a-dt*A0*h)
        rn = up((r+dt*u*u)/(1-4*dt*h))
        mn = up(m+2*dt*A0**4*F("1.035")*b*u*u)
        un = up((u+dt*F(".008"))/(1+dt*F(".955")))
        require(4*mn > A0**2 and an > F("4.56") and mn < an**2
                and A+u*u/2+rn < F(".02"), "Geometric and matter bounds")
        slope = down(1/an**2-2*mn/an**4-F("1.02")*(3*u*u+4*rn)-b*u*u)
        require(slope > 0, "Positive H derivative")
        least = min(least, slope)
        h = up(h-dt*slope)
        a, r, u, m = an, rn, un, mn
        if h < 0:
            return dict(max_time_after_crest=float(n*dt), radius_floor=float(a),
                        Hdot_floor=float(least), mass_cap=float(m), r_cap=float(r))
    raise ArithmeticError("No crossing established")


def tail_box(t, mu=None):
    # Center on the supplied binary64 data. Enclose a rectangular neighborhood
    # in five independent coordinates, with mass determined by the junction.
    a, H, phi, u, r = (F(t[k]) for k in ("a","H","phi","u","r"))
    def excess(phi, u):
        x = phi/D
        return u*u/2-A*(1-x)**2*(1+2*x)
    delta = excess(phi,u)
    e = A+delta+r
    m = a**4*(H**2+1/a**2-e*(2+e))
    require(abs(m-F(t["mu"])) < F("1e-5"), "Sample constraint")
    if mu is not None:
        require(abs(m-F(mu)) < F("1e-10"), "Mass projection")
    def ends(x, width):
        return x-F(width), x+F(width)
    al, ah = ends(a,"1e-6")
    hl, hh = ends(-H,"5e-7")
    pl, ph = ends(phi,"2e-8")
    ul, uh = ends(u,"5e-6")
    rl, rh = ends(r,"1e-8")
    require(F("4.699") <= al <= ah <= A0 and F(".013") <= hl <= hh <= F(".0143")
            and F(".00104") <= pl <= ph <= F(".00106") and 0 < ul <= uh <= F(".039")
            and 0 <= rl <= rh <= F(".00012"), "Outside the common tail box")
    dl, dh = excess(pl,ul), excess(ph,uh)
    el, eh = A+dl+rl, A+dh+rh
    ml = al**2+al**4*hl**2-ah**4*eh*(2+eh)
    mh = ah**2+ah**4*hh**2-al**4*el*(2+el)
    require(F("9.42") <= ml <= mh <= F("9.61"), "Mass interval")
    if dh < -F(".000005"):
        return "reverse", float(delta)
    require(dl > F(".000013"), "Ascent unresolved")
    if mh <= F("9.566") and 2*dh <= F(".0085")**2:
        return "I", float(delta)
    require(mh <= F("9.469") and 2*dh <= F(".0171")**2 and hh <= F(".0139"),
            "Turn unresolved")
    return "II", float(delta)


def controller(t, mu):
    """Necessary cap at fixed tail geometry, flight mass and radiation."""
    a, H, r, R, v = (t[k] for k in ("a","H","r","R","v"))
    kinetic = t["energy"]*t["speed"]**2
    combined = kinetic+t["heat"]+t["stored"]
    beta = sqrt(1+R*R+v*v)
    E = float(EPS)+combined
    mass = 4*E*(beta-E/R**2)
    flight = mu-mass
    require(t["energy"]==.01 and not t["prescribed"] and t["final_power"]==0
            and t["speed"]>0 and t["closure"] is not None and flight>0
            and abs(E-t["E"])<1e-12 and abs(mass-t["mu_s"])<1e-11,
            "Controller, cutoff or flight budget")
    threshold = float(A+LOSS)+r
    limit = a**4*(H**2+1/a**2-threshold*(2+threshold))-flight
    require(0 < limit < beta**2*R**2 and beta-2*E/R**2>0, "Mass branch")
    cap = limit/(2*(beta+sqrt(beta*beta-limit/R**2)))-float(EPS)
    return dict(flight=flight, kinetic=kinetic, combined=combined, combined_cap=cap,
                kinetic_cap=cap-t["heat"]-t["stored"], headroom=cap-combined)


def calculate(rows, evolve):
    check_ascent()
    boxes = {"I":prove_turn(F(".0143"), F(".0085"), F("9.567")),
             "II":prove_turn(F(".0139"), F(".0171"), F("9.47"))}
    cases, extra = [], []
    for row in rows:
        t, after = row["tail"], row["after"]
        if row["group"] in ("prediction","lower_budget") and row["eta"]==-1 and t["energy"]==.001:
            require(t["status"]=="closed" and t["speed"]>0 and t["final_power"]==0
                    and not t["prescribed"], "Check switch closure")
            box, delta = tail_box(t)
            require(box=="I" and after["status"]=="turned", "Additional velocity case")
            extra.append(dict(f=row["f"],group=row["group"],box=box,delta=delta))
        if row["group"] != "reference":
            continue
        out = evolve(t,True)
        mu = out["tail"]["mu"]
        box, delta = tail_box(t,mu)
        cc = controller(t,mu)
        turn = box != "reverse"
        require((cc["headroom"] > 0)==turn and (out["status"]=="expanding_at_5000")==turn
                and after["status"]==("turned" if turn else "fell_back"),
                "First ascent disagrees")
        events = (("crest","crest"),("turn","bounce")) if turn else (("reversal","reverse"),)
        shift = max(abs(out[event]["elapsed"]+t["coast"]-after[name]) for name,event in events)
        require(shift < 2e-7, "Check the closure clock")
        report = dict(f=row["f"],eta=row["eta"],box=box,delta=delta,controller=cc,
                      clock_discrepancy=shift,projection=out["mu_adjustment"],
                      max_constraint=out["max_constraint"],min_lapse=out["min_lapse"])
        if turn:
            crest, bounce = out["crest"],out["bounce"]
            require(crest["elapsed"] < .044 and bounce["a"] >= boxes[box]["radius_floor"]
                    and bounce["elapsed"]-crest["elapsed"] <= boxes[box]["max_time_after_crest"]
                    and bounce["acceleration"] >= boxes[box]["Hdot_floor"],
                    "Turn outside analytical bounds")
            report.update(crest_from_closure=t["coast"]+crest["elapsed"],
                          turn_from_closure=t["coast"]+bounce["elapsed"],
                          turn_radius=bounce["a"],turn_acceleration=bounce["acceleration"],
                          return_fraction=(t["returned"]+crest["returned"])/t["W"],
                          radiation_fraction=(t["damping"]+crest["damping"])/t["W"],
                          trapping=out["horizon"],H25_from_cut=out["finish"]["H"],
                          equality_from_cut=out["equality"]["elapsed"],
                          radiation_share_5000_from_cut=out["late"]["radiation_share"])
        else:
            require(out["reverse"]["elapsed"] < .08, "Late reversal")
            report.update(reversal_from_closure=t["coast"]+out["reverse"]["elapsed"])
        cases.append(report)
    expect = {(f,eta) for f in (-1.134765625,0.,1.,1.8154296875) for eta in (-1,1)}
    require(len(cases)==8 and {(c["f"],c["eta"]) for c in cases}==expect, "Reference set")
    require(len(extra)==5 and {c["f"] for c in extra}=={-1.134765625,-1.10,-1.12,-1.15,-1.17},
            "Additional velocity set")
    return dict(boxes=boxes,cases=cases,extra_velocity_boxes=extra)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("--research","--input","--output"):
        parser.add_argument(arg,type=Path,required=True)
    args = parser.parse_args()
    post = runpy.run_path(str(args.research/"HDBLAST_RETURN_FEEDBACK_20261212/post/check.py"))
    result = calculate(json.loads(args.input.read_bytes()),post["evolve"])
    with args.output.open("x") as handle:
        handle.write(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+"\n")
