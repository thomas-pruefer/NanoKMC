"""Closed FCC material model, native table and reproducible fixed-population cases."""
import math
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
A = 0.4338  # nm per conventional FCC cell
KT = 8.617333262e-5 * 1373  # eV
TAU = tuple((A * 1e-7)**2 / (12 * d) for d in (0.046, 0.224))
W_FAST = math.exp(-2.59 / KT) / TAU[1]


def between(lo, hi, q):
    return ((18-q)*lo + q*hi) / 18 if 0 < q < 18 else (lo if q == 0 else hi)


def probability(q, d, energy):
    barrier = between(4.69, 2.59, q)
    attempt = between(*TAU, q)
    interaction = between(energy, 0.24, q)
    mobility = (TAU[1] / attempt) * math.exp((2.59 - barrier) / KT)
    return mobility * math.exp(-max(0., d*interaction) / KT)


def marker(q, d):
    # A deliberately asymmetric, binary diagnostic table for event replay.
    return float((3*q + 5*d) % 7 in (0, 1, 3, 5))


def make_plan(group):
    if group == "oxide_clock":
        return [dict(id="oxide_24",cells=62,minority="oxide",count=19066,energy=.24,
                     times=[0,1,5,20,100,1000,4000,16000,40000,77795,155590],
                     marker=False,events=False)]
    if group in ("extended","events"):
        times = ([0,1,10,100,1000,4000,16000,40000,80000,160000] if group=="extended"
                 else [0,1,5,20])
        return [dict(id=phase+"_24", cells=20, minority=phase, count=640,
                     energy=.24,times=times,marker=False,events=(group=="events"))
                for phase in ("Si","oxide")]
    if group == "controls":
        return [dict(id=i, cells=5, minority=s, count=n, energy=.24, times=t,
                     marker=m, events=True) for i,s,n,t,m in [
            ("clock_fast","oxide",1,[0,100,1000,8192],False),
            ("clock_slow","Si",1,[0,100,1000,100000],False),
            ("orientation","Si",225,[0,1,10,40],True)]]
    if group == "box":
        return [dict(id=phase+"_24", cells=62, minority=phase,count=19066,energy=.24,
                     times=[0,1,5,20,100,1000,4000],marker=False,events=False)
                for phase in ("Si","oxide")]
    c, energies, times = ((20,[.16,.24,.32],[0,1,10,100,1000,4000])
                          if group == "pilot" else (62,[.24],[0,1,5,20]))
    return [dict(id=f"{phase}_{round(en*100):02d}",cells=c,minority=phase,
                 count=math.floor(.02*4*c**3+.5),energy=en,times=times,
                 marker=False,events=False)
            for en in energies for phase in ("Si","oxide")]


def prepare(folder, spec):
    folder.mkdir(parents=True, exist_ok=False)
    n = 4*spec["cells"]**3
    minority = 1 if spec["minority"] == "Si" else 0
    labels = bytearray([1-minority])*n
    for index in random.Random(41819).sample(range(n),spec["count"]):
        labels[index] = minority
    with (folder/"sites.csv").open("w",encoding="ascii",newline="\n") as out:
        out.write("site_id,label\n")
        out.writelines(f"{i},{('oxide','Si')[label]}\n" for i,label in enumerate(labels))
    rows = []
    for q in range(19):
        values = [marker(q,d) if spec["marker"] else probability(q,d,spec["energy"])
                  for d in range(-7,8)]
        rows.append(" ".join(format(p,".17g") for p in values))
    (folder/"table.dat").write_bytes(("\n".join(rows)+"\n").encode())
    text = (HERE/"case.toml.in").read_text()
    for key,value in dict(C=spec["cells"],KT=repr(KT),SEED=41903,END=spec["times"][-1],
                          TIMES=str(spec["times"]),EVENTS=",accepted_events=true" if spec["events"] else "").items():
        text=text.replace("@"+key+"@",str(value))
    (folder/"case.toml").write_bytes(text.encode())
