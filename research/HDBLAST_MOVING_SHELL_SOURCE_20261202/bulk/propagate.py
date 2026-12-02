"""Advance the measured radial initial fields and tube clock on a supplied wall trace."""
from hashlib import sha256
import os
from pathlib import Path
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory, gettempdir

import numpy as np


ROOT=Path(__file__).resolve().parent
LOB=np.array([-1.,-1/np.sqrt(5.),1/np.sqrt(5.),1.])


def executable(scratch):
    folder=Path(scratch) if scratch is not None else Path(gettempdir())/"hdblast-moving-bulk-build"
    folder.mkdir(parents=True,exist_ok=True)
    source=ROOT/"collar.cpp"
    target=folder/("collar-"+sha256(source.read_bytes()).hexdigest()[:16])
    if not target.is_file():
        with NamedTemporaryFile(dir=folder,delete=False) as tmp:
            path=Path(tmp.name)
        try:
            subprocess.run(["g++","-std=c++17","-O3","-ffp-contract=off",str(source),"-o",str(path)],check=True)
            os.replace(path,target)
        finally:
            path.unlink(missing_ok=True)
    return target


def subdivide(values,cell_axis,scale):
    if scale==1:
        return values
    if not isinstance(scale,int) or scale<1:
        raise ValueError("Radial subdivision must be a positive integer")
    moved=np.moveaxis(values,(cell_axis,cell_axis+1),(0,1))
    points=(2*np.arange(scale)[:,None]+1+LOB[None,:])/scale-1
    basis=np.ones(points.shape+(4,))
    for j in range(4):
        for k in range(4):
            if j!=k: basis[:,:,j]*=(points-LOB[k])/(LOB[j]-LOB[k])
    fine=np.einsum("cq...,njq->cnj...",moved,basis).reshape((-1,4)+moved.shape[2:])
    return np.moveaxis(fine,(0,1),(cell_axis,cell_axis+1))


def incoming(birth_path, trace, *, mesh_scale=1,cfl=.65,metric="full",geometry=False,scratch=None,
             supplied=None,component="total",extra_pulse=None):
    """Return absolute physical inward fields; components require a specified fixed metric.

    Modes are the two transverse coefficients then the primary axial coefficient.
    'full' sources radial Einstein constraints with all three, 'axial' with the
    axial component alone. 'frozen' uses the parent metric or a supplied t,geo.
    An optional extra_pulse=(tube_start, scale) schedules a second .006-wide
    sin-squared transverse field on an inherited history whose old beams have
    ended. Its squared field integral in tube proper time equals scale**2.
    """
    modes={"full":2,"axial":1,"frozen":0}
    if metric not in modes or component not in ("total","initial","outer","wall"):
        raise ValueError("Invalid metric or component")
    if component!="total" and metric!="frozen":
        raise ValueError("Linear component separation requires a frozen metric")
    exe=executable(scratch)
    t=np.asarray(trace["t"])
    ew=np.asarray(trace["E"])
    if t.ndim!=1 or len(t)<2 or not np.all(np.diff(t)>0) or ew.shape!=(len(t),3):
        raise ValueError("Expected increasing proper times and three wall electric coefficients")
    with np.load(birth_path,allow_pickle=False) as birth, TemporaryDirectory(prefix="hdblast-radial-packet-") as tmp:
        folder=Path(tmp)
        if abs(t[0]-birth["t"][0])>2e-12: raise ValueError("Trace and formation snapshot start at different times")
        state=subdivide(birth["state"],0,mesh_scale)
        num_cells=state.shape[0]
        if component in ("outer","wall"):state=np.zeros_like(state)
        if component in ("initial","outer"):ew=np.zeros_like(ew)
        scale=float(birth["source_scale"]) if component in ("total","outer") else 0.
        wall=np.column_stack([t,*(trace[key] for key in ("a","H","e","p")),ew])
        if not np.isfinite(wall).all(): raise ValueError("Nonfinite matter trace")
        wall.astype("=f8",copy=False).tofile(folder/"wall")
        state.astype("=f8",copy=False).tofile(folder/"state")
        if metric=="frozen":
            data=birth if supplied is None else supplied
            geom=subdivide(data["geo"],1,mesh_scale) if supplied is None else data["geo"]
            if geom.shape!=(len(data["t"]),num_cells,4,5): raise ValueError("Inconsistent prescribed geometry shape")
            np.column_stack([data["t"],geom.reshape((len(geom),-1))]).tofile(folder/"frozen")
        depth=float(birth["depth"])
        options=[]
        if extra_pulse is not None:
            start,amplitude=map(float,extra_pulse)
            if (not np.isfinite((start,amplitude)).all() or float(birth["tube_start"])<6.2576
                    or start<float(birth["tube_start"])):
                raise ValueError("The extra pulse requires a future start and a completed registered outer beam")
            if component in ("total","outer"):
                options=[repr(start),repr(amplitude)]
        subprocess.run([str(exe),str(folder),str(num_cells),repr(depth),str(cfl),repr(float(birth["tube_start"])),
                        repr(scale),str(modes[metric]),str(int(geometry)),*options],check=True)
        r=np.fromfile(folder/"result").reshape(len(t),17)
        if not np.isfinite(r).all() or np.any(np.diff(r[:,3])<=0):
            raise ValueError("Invalid bulk solution or nonmonotone source clock")
        result=dict(t=t.copy(),depth=depth,incoming=r[:,:3],tube_time=r[:,3],outer_lapse=r[:,4],
                    outer_radius=r[:,5],outer_incoming=r[:,6:9],outer_outgoing=r[:,9:12],emitted=r[:,12:15],
                    min_lapse=r[:,15],max_lapse=r[:,16])
        edges=np.fromfile(folder/"boundary").reshape(len(t),8)
        result.update(outer_rx=edges[:,0],outer_u=edges[:,1],wall_potential=edges[:,2:5],outer_potential=edges[:,5:8])
        if geometry:result["geo"]=np.fromfile(folder/"geo").reshape(len(t),num_cells,4,5)
    return result
