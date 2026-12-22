# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Reproduce the ST comparison and check all transverse directions independently."""
from pathlib import Path
import json
import sys
import math
from functools import lru_cache
import numpy as np

here = Path(__file__).resolve().parent
base = here.parents[1] if here.name=="suite_v019" else here.parent
if str(base) not in sys.path:
    sys.path.insert(0,str(base))
from physics_dispatch import invoke
from physics_core import BackgroundAction


def check_curvature(report):
    """Finite differences of the whole ST mass spectrum at an explicitly even point."""
    cfg = report["inputs"]["config"]
    a = report["reports"]["model.export_rge"]
    bg = BackgroundAction(a,cfg["parameters"],cfg["gauge"])
    row = report["summary"]["refined"]["best"]
    q = np.array(row["background"])
    assert abs(q[5])<1e-4
    q[5] = 0.0
    tangents = bg.tangents(q)
    U,s,_ = np.linalg.svd(tangents,full_matrices=True)
    rank = int(np.count_nonzero(s>1e-8))
    assert rank == 3 and q.size == 11
    phys = U[:,rank:]
    orbit = U[:,:rank]
    mu2 = cfg["scale"]**2
    @lru_cache(None)
    def f(key):
        x = np.array(key)
        spectrum = bg.spectrum(x)
        values = [bg.potential(x)]
        for name,mult,sub in (("scalar",1,1.5),("vector",3,5/6),("weyl",-2,1.5)):
            for m2 in spectrum[name+"_m2"]:
                if m2 < 0:
                    raise ValueError("A finite-difference sample has a negative curvature.")
                if m2:
                    values.append(mult*m2**2*(math.log(m2/mu2)-sub)/(64*math.pi**2))
        return math.fsum(values)
    def diff(step):
        D = np.eye(len(q))*step
        center = f(tuple(q))
        def val(d):
            return f(tuple(q+d))-center
        grad = np.array([(val(d)-val(-d))/(2*step) for d in D])
        H = np.empty((len(q),len(q)))
        for i,e in enumerate(D):
            H[i,i] = (val(e)+val(-e))/step**2
            for j,t in enumerate(D[:i]):
                H[i,j] = H[j,i] = (val(e+t)+val(-e-t)-val(e-t)-val(t-e))/(4*step**2)
        return grad,H
    ga,A = diff(0.05)
    gb,B = diff(0.025)
    H = (4*B-A)/3
    g = (4*gb-ga)/3
    err = float(np.linalg.norm(A-B,ord=2))
    eigs = np.linalg.eigvalsh(phys.T@H@phys)
    orbit_res = float(np.linalg.norm(H@orbit,ord=2))
    assert max(abs(g))<1. and orbit_res<0.01 and eigs[0]>max(1.,10*err)
    assert abs(f(tuple(q))-row["potential"])<1e-3
    return dict(background=q.tolist(), mu=cfg["scale"], steps=[0.05,0.025], gauge_rank=rank,
                n_points=f.cache_info().currsize, max_abs_gradient=float(max(abs(g))),
                gauge_residual=orbit_res, hessian_mesh_difference=err,
                projected_curvatures=eigs.tolist(), parity_even_by_construction=True,
                scope="ST control only. Local numerical evidence in Landau gauge, MS-bar, T=0. "
                      "No pole masses, global certificate or RG improvement.")


def study():
    opts = dict(example="st-vacuum",check_scale=180)
    plan = invoke("physics_plan",dict(goal="vacuum-study",inputs=opts))
    assert plan["status"]=="ready"
    r = invoke("physics_run",dict(task="vacuum-study",inputs=opts,detail="full"))
    s = r["summary"]
    assert r["status"]=="partial" and s["precision_check"]["agreed"]
    assert s["tree"]["best"]["parity"]=="preserved" and s["loop"]["best"] is not None
    assert s["fixed_input_scale"]["best"] is None
    assert len(s["fixed_input_scale"]["real_part_only"]["tachyonic"])==3
    rg = invoke("physics_run",dict(task="thresholds",inputs=dict(example="threshold-demo")))
    assert rg["status"]=="complete" and len(rg["summary"]["matches"])==2
    return dict(vacuum=r, independent_hessian=check_curvature(r), separate_toy_rge=rg)


if __name__=="__main__":
    print(json.dumps(study(),indent=2,allow_nan=False,ensure_ascii=False))
